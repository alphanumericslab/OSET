"""Maintainer's decisions of 2026-12-22 (items 142, 147 and 149).

- 142: deflation_pica_den_kf: the smoother windows innov_wlen_s and r_adapt_wlen_s are optional
  (default 0.5 s) and the observation covariance adaptation rate gamma (default 1) and the
  forgetting time tau (s, default None) are optional inputs, so the adaptation window matters.
- 147: ecg_den_phase_domain_gp and ecg_den_time_domain_gp: the default percentile p of
  NOISE_VAR_EST_METHOD 'PERCENTILE' is 50 percent (the median; it was 0.5 percent).
- 149: ecg_den_seg_wise_smoother_adaptive and _filtfilt: the channels are independent (one carried
  smoothness factor and one reference RMS per channel); legacy keeps the coupling.

Mirrored in matlab/tests/unit/test_deflation_gp_segwise_options.m.
"""

import warnings

import numpy as np
import pytest

from oset.bss.deflation import deflation_pica_den_kf
from oset.ecg.denoising import (
    ecg_den_phase_domain_gp,
    ecg_den_seg_wise_smoother_adaptive,
    ecg_den_seg_wise_smoother_filtfilt,
    ecg_den_time_domain_gp,
)

pytestmark = pytest.mark.unit


# ---- 142: deflation_pica_den_kf

def _deflation_problem():
    """Two channels of a synthetic three-kernel ECG (fs = 500 Hz, 4 s, about 10 beats)."""
    fs, n = 500.0, 2000
    t = np.arange(n) / fs
    w = 2 * np.pi * 1.2
    ph = np.angle(np.exp(1j * (w * t - np.pi)))
    prm = np.array([1.0, -0.2, 0.3, 0.1, 0.1, 0.3, 0.0, -0.3, 1.5])
    ecg = sum(prm[k] * np.exp(-np.angle(np.exp(1j * (ph - prm[6 + k]))) ** 2 / (2 * prm[3 + k] ** 2))
              for k in range(3))
    # deterministic "noise" (identical in MATLAB and Python)
    xm = np.vstack([ecg + 0.05 * np.sin(2 * np.pi * 37 * t),
                    0.5 * ecg + 0.1 * np.sin(2 * np.pi * 23 * t + 0.4) + 0.05 * np.cos(2 * np.pi * 3.1 * t)])
    peaks = np.r_[0.0, (np.diff(ph) < -np.pi).astype(float)]
    return xm, peaks, fs


@pytest.mark.filterwarnings("ignore:ecg_beat_fitter_gmm_auto_segments")
def test_deflation_kf_windows_are_optional():
    """The windows default to 0.5 s (formerly required: an error)."""
    xm, peaks, fs = _deflation_problem()
    ref = deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, "auto", 0.5, 0.5)[0]
    np.testing.assert_array_equal(deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, "auto")[0], ref)
    np.testing.assert_array_equal(deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, "auto", None, None)[0], ref)
    # the explicit defaults gamma = 1, tau = None give the default output
    np.testing.assert_array_equal(
        deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, "auto", 0.5, 0.5, None, None, 1, None)[0], ref)


@pytest.mark.filterwarnings("ignore:ecg_beat_fitter_gmm_auto_segments")
def test_deflation_kf_gamma_makes_the_adaptation_window_matter():
    xm, peaks, fs = _deflation_problem()

    def run(wlen, gamma, tau):
        return deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, "auto", 0.5, wlen, None, None, gamma, tau)[0]

    # without adaptation (gamma = 1) the window has no effect
    np.testing.assert_array_equal(run(0.1, 1, None), run(2, 1, None))
    # with adaptation (gamma < 1) it changes the output, and so does a forgetting time
    assert np.max(np.abs(run(0.1, 0.9, None) - run(2, 0.9, None))) > 1e-9
    assert np.max(np.abs(run(0.5, 1, 0.2) - run(0.5, 1, None))) > 1e-9
    for gamma in (0, 1.5):
        with pytest.raises(ValueError, match="gamma"):
            run(0.5, gamma, None)
    with pytest.raises(ValueError, match="tau"):
        run(0.5, 1, -1)


# ---- 147: default percentile of the GP denoisers

def _gp_problem():
    """A synthetic ECG (fs = 500 Hz, 6 s) with beat-varying deterministic noise."""
    fs, n = 500.0, 3000
    t = np.arange(n) / fs
    ph = np.angle(np.exp(1j * (2 * np.pi * 1.1 * t - np.pi)))
    x = (np.exp(-ph ** 2 / (2 * 0.1 ** 2)) + 0.2 * np.exp(-(ph - 1.4) ** 2 / (2 * 0.3 ** 2))
         + 0.05 * np.sin(2 * np.pi * 31 * t) * (1 + np.sin(2 * np.pi * 0.37 * t)))
    peaks = np.r_[0.0, ((ph[:-1] < 0) & (ph[1:] >= 0)).astype(float)]  # R-peaks at phase 0
    return x, peaks


@pytest.mark.parametrize("fun", [ecg_den_phase_domain_gp, ecg_den_time_domain_gp])
def test_gp_percentile_default_is_the_median(fun):
    x, peaks = _gp_problem()
    base = {"BEAT_AVG_METHOD": "MEAN", "NOISE_VAR_EST_METHOD": "PERCENTILE"}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v_def = fun(x, peaks, dict(base))[2]
        v50 = fun(x, peaks, {**base, "p": 50})[2]
        v05 = fun(x, peaks, {**base, "p": 0.5})[2]
    assert v_def == v50
    assert v_def > v05  # the 0.5th percentile was almost the minimum STD


# (The deprecated MATLAB wrappers ECGPhaseDomainMAPFilter and ECGTimeDomainMAPFilter, which keep
# the former p = 0.5, have no Python counterpart.)


# ---- 149: independent channels of the segment-wise smoothers

def _segwise_problem():
    """Two channels of very different amplitudes (fs = 500 Hz, 4 s)."""
    t = np.arange(2000) / 500
    return np.vstack([np.sin(2 * np.pi * 1.3 * t) + 0.2 * np.sin(2 * np.pi * 40 * t),
                      10 * np.cos(2 * np.pi * 0.7 * t) + 0.5 * np.sin(2 * np.pi * 55 * t + 0.3)])


# (mode, SmoothnessFactor, FORGETTING_FACTOR): naive adaptation (reference RMS), the forgetting
# factor, and the bisection bracket of mode 2 (whose effect is at the bisection accuracy)
@pytest.mark.parametrize("m, sf, ff", [(4, 10, 1), (3, 0.01, 0.5), (2, 0.5, 1), (2, 0.5, 0.5),
                                       (5, 0.1, 0.7)])
def test_segwise_adaptive_channels_are_independent(m, sf, ff):
    x = _segwise_problem()
    out = ecg_den_seg_wise_smoother_adaptive(x, sf, m, 2, 400, None, None, ff)
    for ch in range(2):
        single = ecg_den_seg_wise_smoother_adaptive(x[ch], sf, m, 2, 400, None, None, ff)
        np.testing.assert_allclose(out[1][ch], single[1], rtol=0, atol=1e-12 * np.max(np.abs(single[1])))
        np.testing.assert_allclose(out[2][ch], single[2][0], rtol=1e-12)
        np.testing.assert_allclose(out[3][ch], single[3][0], rtol=1e-12)


@pytest.mark.parametrize("m, sf, ff", [(4, 10, 1), (3, 0.01, 0.5), (2, 0.5, 1), (2, 0.5, 0.5)])
def test_segwise_filtfilt_channels_are_independent(m, sf, ff):
    x = _segwise_problem()
    out = ecg_den_seg_wise_smoother_filtfilt(x, sf, m, 2, 400, None, None, ff)
    for ch in range(2):
        single = ecg_den_seg_wise_smoother_filtfilt(x[ch], sf, m, 2, 400, None, None, ff)
        for k in (1, 2):
            np.testing.assert_allclose(out[k][ch], single[k], rtol=0, atol=1e-12 * np.max(np.abs(single[k])))
        for k in (3, 4):
            np.testing.assert_allclose(out[k][ch], single[k][0], rtol=1e-12)


def test_segwise_legacy_keeps_the_channel_coupling():
    """legacy = True (the deprecated wrappers): the second channel depends on the first in mode 4."""
    x = _segwise_problem()
    y = ecg_den_seg_wise_smoother_adaptive(x, 10, 4, 2, 400, legacy=True)[1]
    ys = ecg_den_seg_wise_smoother_adaptive(x[1], 10, 4, 2, 400, legacy=True)[1]
    assert np.max(np.abs(y[1] - ys)) > 1e-6
    y = ecg_den_seg_wise_smoother_filtfilt(x, 10, 4, 2, 400, legacy=True)[1]
    ys = ecg_den_seg_wise_smoother_filtfilt(x[1], 10, 4, 2, 400, legacy=True)[1]
    assert np.max(np.abs(y[1] - ys)) > 1e-6
