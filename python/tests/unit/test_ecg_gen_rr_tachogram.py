"""ecg_gen_rr_tachogram: exact moments, Hermitian design, LF/HF spectrum, reproducibility and input checks."""

import numpy as np
import pytest
from scipy.signal import welch

from oset._compat import replay_random, rng
from oset.ecg import ecg_gen_rr_tachogram

pytestmark = pytest.mark.unit
# Typical values of McSharry et al. (2003): 60 bpm +- 1 bpm, LF 0.1 Hz, HF 0.25 Hz, widths 0.01 Hz, LF/HF 0.5
TYPICAL = {"hr_mean": 60.0, "hr_std": 1.0, "f_lf": 0.1, "f_hf": 0.25, "c_lf": 0.01, "c_hf": 0.01,
           "lf_hf_ratio": 0.5}


@pytest.mark.parametrize("N", [2, 3, 4, 5, 127, 128, 1001, 1024])
def test_exact_mean_and_std(N):
    rng(3)
    rr, S, f = ecg_gen_rr_tachogram(N, 1.0, **TYPICAL)
    assert rr.shape == (N,) and S.shape == f.shape == (N // 2 + 1,)
    np.testing.assert_allclose(f, np.arange(N // 2 + 1) / N)
    assert np.mean(rr) == pytest.approx(60 / 60, rel=1e-13)
    assert np.std(rr, ddof=1) == pytest.approx(60 * 1 / 60 ** 2, rel=1e-12)


@pytest.mark.parametrize("N", [6, 7])
def test_matches_explicit_cosine_sum(N):
    """The series is the cosine sum of the design: amplitudes sqrt(S), phases 2 pi u, real Nyquist bin."""
    fs, p = 2.5, dict(TYPICAL, c_lf=0.2, c_hf=0.3)  # wide lobes so that every bin carries power
    u = np.array([0.1, 0.7, 0.35, 0.8])[:N // 2]
    with replay_random(rand=u) as rr_draws:
        rr, S, _ = ecg_gen_rr_tachogram(N, fs, **p)
    assert not rr_draws.left
    n = np.arange(N)
    x = sum(2 * np.sqrt(S[k]) * np.cos(2 * np.pi * k * n / N + 2 * np.pi * u[k - 1]) for k in range(1, (N + 1) // 2))
    if N % 2 == 0:
        x = x + np.sqrt(S[N // 2]) * (-1.0 if u[-1] >= 0.5 else 1.0) * (-1.0) ** n
    x = x - x.mean()
    rr_mean, rr_std = 60 / p["hr_mean"], 60 * p["hr_std"] / p["hr_mean"] ** 2
    np.testing.assert_allclose(rr, rr_mean + rr_std * x / np.std(x, ddof=1), rtol=1e-12)


@pytest.mark.parametrize("N", [500, 501])
def test_amplitude_spectrum_is_the_design(N):
    """|DFT| of the centred series is proportional to sqrt(S): only the phases are random."""
    rng(5)
    rr, S, _ = ecg_gen_rr_tachogram(N, 2.0, **dict(TYPICAL, c_lf=0.05, c_hf=0.08))
    A = np.abs(np.fft.fft(rr - rr.mean()))[:N // 2 + 1]
    k = np.flatnonzero(S > 1e-6 * S.max())
    k = k[k > 0]  # the DC bin is zero by design
    ratio = A[k] / np.sqrt(S[k])
    np.testing.assert_allclose(ratio, ratio[0], rtol=1e-8)
    assert A[0] < 1e-12


def test_lf_hf_peaks_and_power_ratio():
    rng(1)
    fs, p = 4.0, dict(TYPICAL, hr_mean=70.0, hr_std=3.0, c_hf=0.02)
    rr, S, f = ecg_gen_rr_tachogram(2 ** 16, fs, **p)
    fw, P = welch(rr - rr.mean(), fs=fs, nperseg=4096)
    lo, hi = (fw > 0.04) & (fw < 0.17), (fw > 0.17) & (fw < 0.4)
    assert fw[lo][np.argmax(P[lo])] == pytest.approx(p["f_lf"], abs=0.005)
    assert fw[hi][np.argmax(P[hi])] == pytest.approx(p["f_hf"], abs=0.005)
    assert P[lo].sum() / P[hi].sum() == pytest.approx(p["lf_hf_ratio"], rel=0.1)
    # The design PSD (s^2/Hz) integrates to rr_std^2, with the LF/HF split of the ratio
    rr_std = 60 * p["hr_std"] / p["hr_mean"] ** 2
    assert np.trapezoid(S, f) == pytest.approx(rr_std ** 2, rel=1e-6)
    assert np.trapezoid(S[f < 0.17], f[f < 0.17]) / np.trapezoid(S[f > 0.17], f[f > 0.17]) == \
        pytest.approx(p["lf_hf_ratio"], rel=1e-3)


def test_pure_hf_and_constant_series():
    rng(2)
    rr, S, f = ecg_gen_rr_tachogram(4096, 1.0, **dict(TYPICAL, lf_hf_ratio=0.0))
    assert S[np.abs(f - 0.1) < 0.03].max() < 1e-20 * S.max()
    rr, S, _ = ecg_gen_rr_tachogram(100, 1.0, **dict(TYPICAL, hr_mean=75.0, hr_std=0.0))
    np.testing.assert_array_equal(rr, np.full(100, 0.8))
    assert not S.any()


def test_reproducible_with_seed():
    rng(7)
    a = ecg_gen_rr_tachogram(300, 1.5, **TYPICAL)[0]
    rng(7)
    b = ecg_gen_rr_tachogram(300, 1.5, **TYPICAL)[0]
    c = ecg_gen_rr_tachogram(300, 1.5, **TYPICAL)[0]
    np.testing.assert_array_equal(a, b)
    assert not np.allclose(b, c)


def test_draws_floor_half_n_uniforms():
    for N in (10, 11):
        with replay_random(rand=np.linspace(0.05, 0.95, N // 2)) as r:
            ecg_gen_rr_tachogram(N, 1.0, **dict(TYPICAL, c_lf=0.1, c_hf=0.1))
        assert not r.left


@pytest.mark.parametrize("N, fs, kw", [
    (1, 1.0, {}), (10.5, 1.0, {}), (np.nan, 1.0, {}), ([10, 20], 1.0, {}),
    (100, 0.0, {}), (100, -1.0, {}), (100, np.inf, {}),
    (100, 1.0, {"hr_mean": 0.0}), (100, 1.0, {"hr_std": -1.0}),
    (100, 1.0, {"c_lf": 0.0}), (100, 1.0, {"c_hf": -0.01}),
    (100, 1.0, {"f_hf": 0.5}), (100, 1.0, {"f_lf": -0.1}),
    (100, 1.0, {"lf_hf_ratio": -0.5}), (100, 1.0, {"hr_std": np.nan}),
])
def test_input_validation(N, fs, kw):
    with pytest.raises(ValueError):
        ecg_gen_rr_tachogram(N, fs, **dict(TYPICAL, **kw))


def test_zero_design_spectrum_raises():
    # Lobes far narrower than the bin spacing and between bins: no power on the DFT grid
    with pytest.raises(ValueError, match="zero on the DFT grid"):
        ecg_gen_rr_tachogram(10, 1.0, **dict(TYPICAL, f_lf=0.15, f_hf=0.25, c_lf=1e-4, c_hf=1e-4))
