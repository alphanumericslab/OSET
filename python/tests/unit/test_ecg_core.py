"""ECG phase, averaging, heart-rate and denoising tools."""

import numpy as np
import pytest
from _signals import ecg_like

from oset.ecg.beats import avg_beat_calculator, avg_beat_calculator_phase_domain
from oset.ecg.denoising import (
    ecg_den_lti_smoother,
    ecg_den_seg_wise_smoother,
    ecg_den_wavelet,
    optimal_smoothness_factor,
)
from oset.ecg.features import ecg_polarity
from oset.ecg.modeling import findknots, vcg_construction
from oset.ecg.peak_detection import peak_det_adaptive_hr, peak_det_intermed
from oset.ecg.phase import phase2kernel, phase_calculator, phase_shifter
from oset.ecg.rhythm import hr_calculation

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def ecg():
    x, r = ecg_like(FS, 12, 1.2)
    peaks = np.zeros(len(x))
    peaks[r] = 1
    return x, r, peaks


def test_phase(ecg):
    _, r, peaks = ecg
    phase, pp = phase_calculator(peaks)
    np.testing.assert_allclose(phase[r], 0, atol=1e-12)
    assert np.all((phase >= -np.pi) & (phase <= np.pi)) and np.all((pp >= 0) & (pp < 2 * np.pi))
    shifted = phase_shifter(phase, 2 * np.pi)
    np.testing.assert_allclose(np.exp(1j * shifted), np.exp(1j * phase), atol=1e-12)
    K = phase2kernel(phase, 10, 0)
    assert K.shape == (10, len(phase)) and np.all(K.sum(axis=0) == 1)
    with pytest.raises(ValueError):
        phase2kernel(phase, 0, 0.1)


def test_average_beats(ecg):
    x, _r, peaks = ecg
    mn, _sd = avg_beat_calculator(x, peaks, 20)
    assert mn.shape == (40,) and np.argmax(mn) == 19  # the R-peak is the last sample of the left half
    with pytest.raises(ValueError):
        avg_beat_calculator(x, peaks, 20, "bogus")
    phase, _ = phase_calculator(peaks)
    m, _s, _mp, _md, n = avg_beat_calculator_phase_domain(x, phase, 100, 0)
    assert m.shape == (100,) and n.sum() == len(x) and np.argmax(m) in (49, 50)


def _binned(full, bins):
    """three samples per non-empty bin k (1-based) at its centre phase, values k + [-0.1, 0, 0.1]"""
    centres = 2 * np.pi * np.arange(bins) / bins - np.pi
    full = np.asarray(full)
    x = (np.repeat(full, 3) + np.tile([-0.1, 0, 0.1], len(full))).astype(float)
    return x, np.repeat(centres[full - 1], 3), centres


def test_avg_beat_phase_domain_empty_bins():
    # matlab_issues item 67: empty phase bins are filled by circular linear interpolation over the
    # non-empty bins, with a warning
    import warnings

    bins = 20
    x, ph, centres = _binned(np.arange(1, bins + 1), bins)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        avg_beat_calculator_phase_domain(x, ph, bins, 0)  # full coverage: no warning
    full = np.setdiff1d(np.arange(1, bins + 1), [10, 11, 12])
    x, ph, _ = _binned(full, bins)
    with pytest.warns(UserWarning, match="3 of the 20 phase bins have no samples"):
        m, sd, mp, md, n = avg_beat_calculator_phase_domain(x, ph, bins, 0)
    np.testing.assert_allclose(m, np.arange(1, bins + 1), atol=1e-12)
    np.testing.assert_allclose(md, np.arange(1, bins + 1), atol=1e-12)
    np.testing.assert_allclose(sd, 0.1, atol=1e-12)
    np.testing.assert_allclose(mp, centres, atol=1e-12)
    np.testing.assert_array_equal(n[9:12], [6, 6, 6])
    x, ph, _ = _binned(np.arange(1, 19), bins)  # empty bins 19-20: across +-pi between bins 18 and 1
    with pytest.warns(UserWarning):
        m, sd, mp, _md, n = avg_beat_calculator_phase_domain(x, ph, bins, 0)
    np.testing.assert_allclose(m[18:], [(2 * 18 + 1) / 3, (18 + 2 * 1) / 3], atol=1e-12)
    np.testing.assert_allclose(mp[18:], centres[18:], atol=1e-12)
    assert np.all(sd >= 0) and np.all(np.diff(mp) > 0)
    np.testing.assert_array_equal(n[18:], [6, 6])
    x, ph, _ = _binned(np.arange(2, bins + 1), bins)  # empty bin 1: phase -pi, between bins 20 and 2
    with pytest.warns(UserWarning):
        m, _sd, mp, _md, _n = avg_beat_calculator_phase_domain(x, ph, bins, 0)
    np.testing.assert_allclose([m[0], mp[0]], [(20 + 2) / 2, -np.pi], atol=1e-12)


def test_heart_rate_and_intermediate_peaks(ecg):
    x, r, peaks = ecg
    hr = hr_calculation(x, 1.2, FS, None, "median")[0]
    assert hr == pytest.approx(72, abs=2)
    hr2, _, _ = hr_calculation(x, 1.2, FS, "POWER-ENVELOPE", "median", {"wlen": 10})
    assert hr2 == pytest.approx(72, abs=2)
    with pytest.raises(ValueError):
        hr_calculation(x, 1.2, FS, "BOGUS")
    # a 1 x N array (MATLAB row) is a vector for the single-channel methods
    for method in ("LOCAL-PEAKS", "LOCAL-PEAKS-REFINED", "POWER-ENVELOPE"):
        ref = hr_calculation(x, 1.2, FS, method, "mean", {"wlen": 10})
        row = hr_calculation(x[None, :], 1.2, FS, method, "mean", {"wlen": 10})
        assert row[0] == ref[0] and np.array_equal(np.ravel(row[1]), np.ravel(ref[1]))
    _p, idx = peak_det_adaptive_hr(x, 1.2, FS)
    assert all(np.min(np.abs(idx - k)) <= 2 for k in r[1:-1])
    _p, idx2 = peak_det_adaptive_hr(x, 1.2, FS, 1, [0.4, 0.7])  # custom thresholds (open issue 6)
    assert all(np.min(np.abs(idx2 - k)) <= 2 for k in r[1:-1])
    assert np.array_equal(peak_det_adaptive_hr(x, 1.2, FS, 1, [0.5, 0.8])[1], peak_det_adaptive_hr(x, 1.2, FS, 1)[1])
    ip, lag = peak_det_intermed(-x, peaks, 40, 1, 1, 2)
    assert ip.shape == x.shape and lag.shape[0] >= len(r)


def test_smoothers_preserve_smooth_signals():
    t = np.linspace(0, 1, 600)
    x = np.sin(2 * np.pi * 2 * t)
    with pytest.warns(UserWarning):
        y = ecg_den_lti_smoother(x)
    assert np.max(np.abs(y - x)[50:-50]) < 0.05
    y, _y1 = ecg_den_seg_wise_smoother(np.vstack([x, x]), 2, 100, 1.0, 3, 3, False, False)
    assert y.shape == (2, 600) and np.max(np.abs(y - x)[:, 10:-10]) < 0.05
    ym, _ya = ecg_den_wavelet(x + 0.05 * np.random.default_rng(0).standard_normal(600))
    assert ym.shape == x.shape and np.std(ym - x) < 0.05


def test_optimal_smoothness_factor_modes():
    rng = np.random.default_rng(0)
    x, b, s = rng.standard_normal(100), 0.1 * rng.standard_normal(100), 1 + rng.random(100)
    pf, cc, _ee, lc, _le = optimal_smoothness_factor(x, b, s, 0, 2.0, np.inf, 1, 1e-6, 50, 1, 10, 5)
    assert pf == 2.0 and lc.shape == (10,)
    pf, cc, *_ = optimal_smoothness_factor(x, b, s, 4, 2.0, 1.0, 1, 1e-6, 50, 0.5, 10, 5)
    assert np.isfinite(cc) and cc > 0  # modes 4 and 5 return their costs (they were None)
    with pytest.raises(ValueError):
        optimal_smoothness_factor(x, b, s, 9, 2.0)


def test_findknots_and_polarity():
    x = np.r_[np.linspace(0, 1, 50), np.linspace(1, 0, 50)]
    k = findknots(x, 3)
    np.testing.assert_array_equal(k, [0, 49, 99])
    with pytest.raises(ValueError):
        findknots(x, 2)
    pos = np.zeros(1000)
    pos[::100] = 1
    assert ecg_polarity(np.vstack([pos, -pos]), 250).tolist() == [True, False]


def test_vcg_construction():
    e = np.random.default_rng(1).standard_normal((3, 50))
    vcg = vcg_construction(e, ["Vx", "Vy", "Vz"])
    np.testing.assert_allclose(vcg, e)
    vcg2 = vcg_construction(e, ["Vx", "Vy", "Vz"], {"Vx": [1, 1, 0]})
    assert not np.allclose(vcg2, e)  # custom lead vectors are used
    with pytest.raises(ValueError):
        vcg_construction(e, ["Vx", "Vy", "Q"])


def test_optimal_smoothness_factor_mode1_costs_at_returned_factor():
    # matlab_issues item 70: mode 1 (gamma = 4) returns lambda = 1/4; its costs equal those of
    # mode 0 at lambda = 1/4 (cc and ee swap roles; cc is per sample)
    rng = np.random.default_rng(0)
    x, b, s = rng.standard_normal(50), 0.1 * rng.standard_normal(50), 1 + rng.random(50)
    pf1, cc1, ee1, *_ = optimal_smoothness_factor(x, b, s, 1, 4.0, np.inf, 1, 1e-6, 50, 1, 10, 5)
    pf0, cc0, ee0, *_ = optimal_smoothness_factor(x, b, s, 0, 0.25, np.inf, 1, 1e-6, 50, 1, 10, 5)
    assert pf1 == pf0 == 0.25
    np.testing.assert_allclose([ee1, cc1 * 50], [cc0, ee0], rtol=1e-12)


def test_optimal_smoothness_factor_zero_singular_value():
    # A zero singular value (DC term of a DCT basis, in the null space of D) made the fidelity cost
    # 0/0 = NaN at gamma = 0, so the bisection of modes 3 and 7 returned gamma = 1 (lambda = 1) for
    # any noise level; it now converges to the discrepancy factor (MATLAB twin in test_ecg_core.m)
    n = np.arange(1, 51)
    xx, bb, ss = 1 / n, np.zeros(50), 2 - 2 * np.cos(np.pi * (n - 1) / 50)
    assert ss[0] == 0
    for sigma2 in (1e-4, 1e-3):  # lambda about 0.1 and 5 (1e-3 returned lambda = 1 before the fix)
        pf, cc, *_ = optimal_smoothness_factor(xx, bb, ss, 3, sigma2, np.inf, 1, 1e-10, 200, 1, 10, 5)
        assert np.isfinite(pf) and abs(pf - 1.0) > 0.05
        np.testing.assert_allclose(cc, sigma2, rtol=1e-6)  # fidelity cost per sample = noise variance
        _, _, ee0, *_ = optimal_smoothness_factor(xx, bb, ss, 0, pf, np.inf, 1, 1e-10, 200, 1, 10, 5)
        np.testing.assert_allclose(ee0 / 50, sigma2, rtol=1e-6)
        pf7, cc7, *_ = optimal_smoothness_factor(xx, bb, ss, 7, sigma2, np.inf, 1, 1e-10, 200, 1, 10, 5)
        assert np.isfinite(pf7) and np.isfinite(cc7)
