"""Synthetic ECG/VCG/noise generators: shapes, statistics and reproducibility."""

import numpy as np
import pytest

from oset._compat import rng
from oset.ecg.modeling import (
    ecg_gen_from_phase,
    ecg_gen_gmm,
    ecg_gen_inv_t_wave,
    ecg_gen_stochastic,
    ecg_gen_twa,
    ecg_gen_warping,
    gaussian_mixture_model,
    vcg_gen_abnormal,
    vcg_gen_direct_sum,
    vcg_gen_state_space,
    vcg_gen_stochastic,
    vcg_gen_var_hr,
)
from oset.generic.noise import biosignal_noise_gen, colored_noise_gen

pytestmark = pytest.mark.unit
ALPHA = np.array([1.2, -5.0, 30.0, -7.5, 0.75])
B = np.array([0.25, 0.1, 0.1, 0.1, 0.4])
THETA = np.array([-np.pi / 3, -np.pi / 12, 0.0, np.pi / 12, np.pi / 2])
BEAT = {"f": 1.2, "f_deviations": 0.05, "alpha": ALPHA, "delta_alpha": 0.1, "b": B, "delta_b": 0.1,
        "theta": THETA, "delta_theta": 0.05, "T_onset": 0.12, "T_offset": 0.35}
VCG = {k: {"x": ALPHA, "y": 0.5 * ALPHA, "z": -0.3 * ALPHA}[k] for k in "xyz"}


def test_gmm_peaks_at_r_wave():
    t = np.linspace(-np.pi, np.pi, 1001)
    x = gaussian_mixture_model({"alpha": ALPHA, "b": B, "theta": THETA}, t)
    assert abs(t[np.argmax(x)]) < 0.01 and np.max(x) == pytest.approx(30 + 0.75 * np.exp(-(np.pi / 2) ** 2 / 0.32), rel=0.05)
    # ecg_gen_from_phase and ecg_gen_gmm wrap the kernels around +-pi (the plain sum does not)
    ecg, _ = ecg_gen_gmm(t, 0.0, ALPHA, B, THETA)
    np.testing.assert_allclose(ecg_gen_from_phase(np.r_[ALPHA, B, THETA], t), ecg, rtol=0, atol=1e-12)
    np.testing.assert_allclose(ecg_gen_from_phase(np.r_[ALPHA, B, THETA], t), x, rtol=0, atol=1e-3)


def test_ecg_gen_from_phase_continuous_at_phase_wrap():
    # A wide kernel centred near +pi continues across the beat boundary (mod phase distance):
    # the model is 2 pi-periodic, so the values just before +pi and just after -pi are close
    params = {"alpha": [1, 0.03], "b": [0.1, 0.5], "theta": [0, 2.9]}
    e = 1e-3
    x = ecg_gen_from_phase(params, [np.pi - e, -np.pi + e])
    assert x[1] == pytest.approx(x[0], abs=1e-4)
    assert x[1] > 0.025  # the legacy rem cut the kernel to about 0 here
    np.testing.assert_allclose(ecg_gen_from_phase(params, [-np.pi, 0.3]),
                               ecg_gen_from_phase(params, [np.pi, 0.3 + 2 * np.pi]), rtol=0, atol=1e-12)


def test_noise_power_and_spectrum():
    rng(1)
    for snr in (0, 10):
        n = biosignal_noise_gen(0, 2.0, snr, 20000)
        assert np.mean(n ** 2) == pytest.approx(2.0 / 10 ** (snr / 10), rel=0.05)
    for mode, extra in ((2, ()), (3, ()), (4, ()), (5, ([1, 1, 1],))):
        n = biosignal_noise_gen(mode, 1.0, 0, 5000, 360, *extra)
        assert n.shape == (5000,) and np.mean(n ** 2) == pytest.approx(1.0)
    pink = colored_noise_gen(1.0, 2 ** 14, 1.0, 1.0)
    P = np.abs(np.fft.rfft(pink)) ** 2
    assert np.mean(P[10:100]) > 10 * np.mean(P[-2000:])  # 1/f: low frequencies dominate
    assert np.std(pink, ddof=1) == pytest.approx(1.0)


def test_seed_reproducibility():
    # the last argument of modes 2 to 5 is the 0-based start sample n0 (not a seed)
    a = biosignal_noise_gen(2, 1.0, 0, 100, 360, 4)
    b = biosignal_noise_gen(2, 1.0, 0, 104, 360)[4:]
    np.testing.assert_allclose(a, (b - b.mean()) / b.std(), atol=1e-9)
    with pytest.raises(ValueError):
        biosignal_noise_gen(7, 1.0, 0, 100)
    a = biosignal_noise_gen(0, 1.0, 0, 100, 7)
    b = biosignal_noise_gen(0, 1.0, 0, 100, 7)
    np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("gen", [
    lambda: ecg_gen_warping(3000, 500, BEAT, 300, 2),
    lambda: ecg_gen_inv_t_wave(3000, 500, BEAT, 300, 2, 3),
    lambda: ecg_gen_twa(3000, 500, {**BEAT, "STM": [[0.1, 0.9], [0.9, 0.1]], "TWA_fluct_factor": 0.3},
                        300, 2, 3),
    lambda: ecg_gen_stochastic(3000, 500, {**BEAT, "theta0": 0.0}),
])
def test_ecg_generators_beat_rate(gen):
    rng(2)
    ecg, phi = gen()
    assert ecg.shape == phi.shape == (3000,)
    beats = np.count_nonzero(np.diff(phi) < -np.pi)
    assert abs(beats - 6 * 1.2) <= 2  # 6 s at 1.2 Hz


def test_vcg_generators():
    for vcg, phi in (vcg_gen_state_space(2000, 500, 1.0, VCG, {k: B for k in "xyz"},
                                         {k: THETA for k in "xyz"}, 0.0),
                     vcg_gen_direct_sum(2000, 500, 1.0, VCG, {k: B for k in "xyz"},
                                        {k: THETA for k in "xyz"}, 0.0)):
        assert set(vcg) == {"x", "y", "z"} and len(vcg["x"]) == 2000
        assert np.max(vcg["x"]) == pytest.approx(30, rel=0.1)
    rng(3)
    vcg, _ = vcg_gen_stochastic(2000, 500, 1.0, 0.1, VCG, 0.1, {k: B for k in "xyz"}, 0.1,
                                {k: THETA for k in "xyz"}, 0.05, 0.0)
    assert len(vcg["z"]) == 2000
    vcg, _ = vcg_gen_abnormal(2000, 500, 1.0, [VCG, VCG], [{k: B for k in "xyz"}] * 2,
                              [{k: THETA for k in "xyz"}] * 2, 0.0, [[0.5, 0.5], [0.5, 0.5]], 0)
    assert len(vcg["y"]) == 2000
    for method in ("MATRIX", "LOOP"):
        vcg, phi = vcg_gen_var_hr([60, 60, 60], 500, VCG, {k: B for k in "xyz"},
                                  {k: THETA for k in "xyz"}, -np.pi, method)
        assert len(vcg["x"]) == len(phi) and abs(len(phi) - 1500) <= 2


def test_gaus_fit_argument_check():
    from oset.ecg.modeling import gaus_fit, gaus_grad, gaus_val
    t = np.linspace(-1, 1, 200)
    p0 = np.array([1, 0.2, 0])
    x = gaus_val(t, p0)
    with pytest.raises(ValueError, match="pst_var"):  # a prior without the noise variance
        gaus_fit(t, x, [0.8, 0.3, 0.1], [-5, 0.01, -1], [5, 1, 1], p0, np.eye(3))
    assert gaus_grad(t, p0).shape == (3, 200)


def test_gaus_fit_full_output_and_options():
    # the six additional outputs and the options input of the MATLAB function (lsqnonlin)
    from oset.ecg.modeling import gaus_fit, gaus_val
    t = np.linspace(-1, 1, 200)
    x = gaus_val(t, [1, 0.1, 0]) + 0.01 * np.sin(37 * t)
    args = (t, x, [0.5, 0.2, 0.1], [0, 0.15, -1], [0.9, 1, 1])  # the width ends on its lower bound
    p, resnorm, residual, exitflag, output, lam, jacobian = gaus_fit(*args, full_output=True)
    np.testing.assert_array_equal(p, gaus_fit(*args))
    assert p[1] == pytest.approx(0.15) and exitflag in (1, 2, 3)
    np.testing.assert_allclose(residual, gaus_val(t, p) - x, atol=1e-12)
    assert resnorm == pytest.approx(np.sum(residual ** 2)) and jacobian.shape == (200, 3)
    np.testing.assert_allclose(lam["lower"], [0, 2 * jacobian[:, 1] @ residual, 0])
    assert lam["lower"][1] > 0 and not lam["upper"].any()
    assert output["funcCount"] >= output["iterations"] >= 1
    assert gaus_fit(*args, options={"max_nfev": 1}, full_output=True)[3] == 0  # evaluation limit


def test_noise_non_integer_fs():
    # fs need not be an integer (item 114): the rate ratio is approximated as MATLAB rat does
    from oset._compat import rat
    assert rat(250.5 / 360) == (167, 240) and rat(250.3 / 360) == (2503, 3600) and rat(99.99 / 360) == (558, 2009)
    for mode in (2, 3, 4):
        n = biosignal_noise_gen(mode, 1.0, 0, 3000, 250.5)
        assert n.shape == (3000,) and np.mean(n ** 2) == pytest.approx(1, rel=1e-10)
    n = biosignal_noise_gen(5, 1.0, 0, 3000, 333.3, [1, 1, 1])
    assert n.shape == (3000,) and np.mean(n ** 2) == pytest.approx(1, rel=1e-10)


def test_noise_channel_settings():
    # item 114: record rows of each mode are named settings (0-based; MATLAB row 1 is row 0)
    import importlib

    mod = importlib.import_module("oset.generic.noise.biosignal_noise_gen")  # the module, not the function
    assert (mod.MA_ROW, mod.EM_ROW, mod.BW_ROW) == (0, 1, 1)
    assert (mod.MIX_BW_ROW, mod.MIX_EM_ROW, mod.MIX_MA_ROW) == (1, 1, 1)
    ma = mod._record("muscle_artifact", mod.MA_ROW)[:500]
    np.testing.assert_allclose(biosignal_noise_gen(2, 1.0, 0, 500, 360), (ma - ma.mean()) / ma.std(), atol=1e-12)
    # diversity: the muscle component of the mixture is the other MA channel, not the mode 2 output
    mix_ma = biosignal_noise_gen(5, 1.0, 0, 500, 360, [0, 0, 1])
    assert not np.allclose(mix_ma, biosignal_noise_gen(2, 1.0, 0, 500, 360), atol=1e-3)
