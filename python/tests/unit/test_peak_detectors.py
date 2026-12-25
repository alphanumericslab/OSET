"""Shared behaviour of the R-peak detectors: 0-based indexes on a synthetic ECG."""

import numpy as np
import pytest
from _signals import ecg_like

from oset._compat import mround
from oset.ecg.peak_detection import (
    peak_det_adaptive_hr,
    peak_det_amp_threshold,
    peak_det_intermed,
    peak_det_local_search,
    peak_det_matched_filter,
    peak_det_matched_filter_robust,
    peak_det_matched_filter_segment,
    peak_det_modified_pan_tompkins,
    peak_det_simple,
    peak_det_two_stage_matched_filter,
)

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def ecg():
    return ecg_like(FS, 12, 1.2)


def _check(peaks, idx, r, tol=2):
    assert peaks.shape[0] > idx.max()
    np.testing.assert_array_equal(np.flatnonzero(peaks), idx)
    assert idx.dtype.kind == "i"
    # every true R-peak is found within tol samples (0-based indexes)
    assert all(np.min(np.abs(idx - k)) <= tol for k in r[1:-1])


def test_peak_det_simple(ecg):
    x, r = ecg
    _check(*peak_det_simple(x, 1.2 / FS, 1), r)


def test_peak_det_local_search_defaults(ecg):
    x, r = ecg
    _check(*peak_det_local_search(x, 1.2 / FS), r)
    _check(*peak_det_local_search(x, 1.2 / FS, None, 3), r)
    with pytest.raises(ValueError):
        peak_det_local_search(x, 1.2 / FS, 1, 4)


def test_peak_det_amp_threshold(ecg):
    x, r = ecg
    _check(*peak_det_amp_threshold(x, 1.2 / FS, 0.5), r)
    with pytest.raises(ValueError):
        peak_det_amp_threshold(x, 1.2 / FS, 0.5, 1, "BOGUS")


def test_peak_det_modified_pan_tompkins(ecg):
    x, r = ecg
    peaks, idx, width = peak_det_modified_pan_tompkins(x, FS)
    _check(peaks, idx, r)
    assert width.shape == idx.shape


def _tall_t_ecg(fs, n=12, rr=0.9):
    # R (SD 8 ms) and a tall, slow T wave (0.8 of R, SD 50 ms) 300 ms after it: the T bump of the
    # energy envelope crosses the threshold; R sample indexes returned with the signal
    t = np.arange(mround((n + 1) * rr * fs)) / fs
    x, r = np.zeros_like(t), []
    for k in range(1, n + 1):
        c = k * rr
        r.append(mround(c * fs))  # half away from zero, as MATLAB round
        x += np.exp(-0.5 * ((t - c) / 0.008) ** 2) + 0.8 * np.exp(-0.5 * ((t - c - 0.30) / 0.05) ** 2)
    return x, np.array(r)


@pytest.mark.parametrize("fs", [500.0, 257.3, 1000.0])
def test_pan_tompkins_refractory_rejects_t_waves(fs):
    x, r = _tall_t_ecg(fs)
    peaks, idx, width = peak_det_modified_pan_tompkins(x, fs)       # default: the rules are on
    _check(peaks, idx, r, tol=3)                                     # T-wave check: only the R peaks
    assert len(idx) == len(r) and width.shape == idx.shape
    for on in (None, True, (0.200, 0.360)):
        np.testing.assert_array_equal(peak_det_modified_pan_tompkins(x, fs, refractory=on)[1], idx)
    assert len(peak_det_modified_pan_tompkins(x, fs, refractory=False)[1]) == 2 * len(r)  # off: every T is a beat
    # lockout alone (no T window): 250 ms keeps the T waves 300 ms after R, 350 ms drops them
    assert len(peak_det_modified_pan_tompkins(x, fs, refractory=(0.25, 0.0))[1]) == 2 * len(r)
    np.testing.assert_array_equal(peak_det_modified_pan_tompkins(x, fs, refractory=(0.35, 0.0))[1], idx)


def test_pan_tompkins_refractory_errors(ecg):
    x, _r = ecg
    for bad in (0.2, (0.2,), (0.2, 0.3, 0.4), (-0.1, 0.3), (0.2, np.nan)):
        with pytest.raises(ValueError):
            peak_det_modified_pan_tompkins(x, FS, refractory=bad)


def test_matched_filters(ecg):
    x, r = ecg
    h = x[r[2] - 10:r[2] + 10]
    peaks, mn, out = peak_det_matched_filter(x, FS, h, 0.3, 2.0)
    assert mn.shape == h.shape and out.shape == x.shape and peaks.sum() >= len(r) - 2
    peaks, out = peak_det_matched_filter_robust(x, FS, h, 1.2)
    assert out.shape == x.shape and peaks.sum() >= len(r) - 2



def test_matched_filter_robust_odd_template_alignment():
    # matlab_issues item 169: symmetric Gaussian beats centred at samples 109, 409, 709 (0-based);
    # with an odd template (L = 21, centre index 10) the robust detector finds the true centres
    # (they were one sample late, floor(L/2)), as peak_det_matched_filter; for even L both
    # detectors agree as before
    fs, sd = 250.0, 3.0
    n = np.arange(1000)
    c = np.array([109, 409, 709])
    x = np.exp(-(n[None, :] - c[:, None]) ** 2 / (2 * sd**2)).sum(axis=0)
    for L in (21, 20):
        h = np.exp(-(np.arange(L) - (L - 1) / 2) ** 2 / (2 * sd**2))
        p = peak_det_matched_filter_robust(x, fs, h, 1)[0]
        q = peak_det_matched_filter(x, fs, h, 0.5, 1)[0]
        np.testing.assert_array_equal(np.flatnonzero(p), np.flatnonzero(q))
        if L % 2:
            np.testing.assert_array_equal(np.flatnonzero(p), c)
    np.testing.assert_array_equal(peak_det_matched_filter_robust(x[:, None], fs, h, 1)[0], p)  # column input


def _mf_beat():
    # synthetic beat of odd length 41 (centred on sample 20, where the matched filter peaks)
    t = np.arange(41) - 20.0
    return np.exp(-t**2 / (2 * 3.0**2)) - 0.3 * np.exp(-(t - 6) ** 2 / (2 * 4.0**2))


def test_matched_filter_mn_weights_favour_low_noise_beats():
    # item 62: 12 beats alternating (amplitude 1, noise 0.02) and (amplitude 0.8, noise 0.3); mn
    # averages the detected beats with inverse residual variances, so it follows the clean beats.
    # Old code (zero rows of the non-peak samples, weights about 1/(beat power)): error 0.14.
    b = _mf_beat()
    rng = np.random.default_rng(0)
    x = np.zeros(250 * 13)
    for i in range(12):
        c = 250 * (i + 1)
        x[c - 20:c + 21] += (1.0, 0.8)[i % 2] * b + (0.02, 0.3)[i % 2] * rng.standard_normal(41)
    peaks, mn, _ = peak_det_matched_filter(x, 250.0, b, 0.3, 2.0)
    idx = np.flatnonzero(peaks)
    assert len(idx) == 12
    seg = np.array([x[k - 20:k + 21] for k in idx])
    plain = seg.mean(axis=0) * np.linalg.norm(b) / np.linalg.norm(seg.mean(axis=0))
    err = np.linalg.norm(mn - b) / np.linalg.norm(b)
    assert err < 0.08
    assert err < 0.5 * np.linalg.norm(plain - b) / np.linalg.norm(b)


def test_matched_filter_mn_guards():
    b = _mf_beat()
    scale = np.linalg.norm(b)
    # one beat: that beat, rescaled to the template energy
    x = np.zeros(300)
    x[130:171] = 2 * b
    peaks, mn, _ = peak_det_matched_filter(x, 250.0, b, 0.3, 2.0)
    np.testing.assert_array_equal(np.flatnonzero(peaks), [150])
    np.testing.assert_allclose(mn, b, rtol=1e-12, atol=1e-12 * scale)
    # a beat cut by the record start is left out when a complete beat exists
    x = np.zeros(400)
    x[:31] = 3 * b[10:]
    x[230:271] = b
    peaks, mn, _ = peak_det_matched_filter(x, 250.0, b, 0.3, 2.0)
    np.testing.assert_array_equal(np.flatnonzero(peaks), [10, 250])
    np.testing.assert_allclose(mn, b, rtol=1e-12, atol=1e-12 * scale)
    # identical beats (zero residual variances): their plain mean
    x = np.zeros(1000)
    for c in (200, 450, 700):
        x[c - 20:c + 21] = b
    peaks, mn, _ = peak_det_matched_filter(x, 250.0, b, 0.3, 2.0)
    assert peaks.sum() == 3 and np.all(np.isfinite(mn))
    np.testing.assert_allclose(mn, b, rtol=1e-12, atol=1e-12 * scale)
    # no beat: NaN with a warning
    with pytest.warns(UserWarning, match="No beat detected: mn is NaN."):
        peaks, mn, _ = peak_det_matched_filter(np.zeros(300), 250.0, b, 0.3, 2.0)
    assert peaks.sum() == 0 and mn.shape == (41,) and np.all(np.isnan(mn))

def test_short_signals_use_clamped_edge_windows(ecg):
    # signals shorter than the edge search window (2*rng): the window is the whole signal
    x = np.array([0, 1, 3, 2, 0, -1, -4, -2, 0, 1], dtype=float)
    np.testing.assert_array_equal(peak_det_simple(x, 1 / 12, 1)[1], [2])
    np.testing.assert_array_equal(peak_det_simple(x, 1 / 12, 0)[1], [6])
    # second round of peak_det_adaptive_hr: 2*rng2 = 320 samples > 300
    t = np.arange(1, 301)
    y = np.exp(-0.5 * ((t - 60) / 3.0) ** 2) + np.exp(-0.5 * ((t - 260) / 3.0) ** 2)
    np.testing.assert_array_equal(peak_det_adaptive_hr(y, 1.25, 250, 1)[1], [59, 259])
    # peak_det_intermed, method 0: a first interval (39 samples) shorter than wlen
    x, r = ecg
    landmarks = np.zeros(len(x))
    landmarks[r] = 1
    landmarks[:400] = 0
    landmarks[39] = 1
    inter = peak_det_intermed(x, landmarks, 150, 2, 1, 0)[0]
    assert inter.shape == x.shape and 0 < np.sum(inter[:39]) <= 2


def test_matched_filter_rr_smoothing_window_exceeding_the_rr_count(ecg):
    # 3 beats (2 RR intervals) with PP_diff_wlen = 8: the window is limited to the RR count
    x, r = ecg
    xs = x[:700]
    rr_corrected, rr, idx = peak_det_matched_filter_segment(xs, r[1] - 10, r[1] + 10, "median",
                                                            8, 5, 50, 1.2, FS, 0)
    assert len(idx) == 3 and len(rr) == len(rr_corrected) == 2
    np.testing.assert_array_equal(rr_corrected, rr)
    idx, rr_corrected, _idx_c, _rr_rule = peak_det_two_stage_matched_filter(
        xs, xs[r[1] - 15:r[1] + 16], xs[r[1] - 5:r[1] + 6], "median", 8, 4, 5, 50, 1.2, FS, 0)
    np.testing.assert_array_equal(idx, r[:3])
    assert len(rr_corrected) == 2


def _gmm_ecg(fs):
    """Gaussian-mixture ECG (ecg_gen_from_phase) with R peaks (phase 0) at the given times."""
    from oset.ecg.modeling.ecg_gen_from_phase import ecg_gen_from_phase
    gmm = {"alpha": [0.12, -0.25, 1.2, -0.3, 0.35], "b": [0.1, 0.05, 0.04, 0.05, 0.3],
           "theta": [-1.2, -0.12, 0.0, 0.12, 1.6]}
    rr = np.array([0.82, 0.9, 0.86, 0.95, 0.88, 0.8, 0.92, 0.85, 0.9, 0.87, 0.83, 0.93, 0.89, 0.86, 0.91] * 2)
    r_times = 0.5 + np.concatenate([[0.0], np.cumsum(rr)])
    t = np.arange(int(np.floor((r_times[-1] + 0.5) * fs))) / fs
    k = np.clip(np.searchsorted(r_times, t, side="right") - 1, 0, len(r_times) - 2)
    ph = 2 * np.pi * (t - r_times[k]) / (r_times[k + 1] - r_times[k])
    return ecg_gen_from_phase(gmm, np.mod(ph + np.pi, 2 * np.pi) - np.pi), r_times * fs


def test_matched_filter_segment_lag_compensated():
    # item 63: the causal envelope smoothing is lag-compensated as in
    # peak_det_matched_filter_pwr_env: on a Gaussian-mixture ECG with known R-peak times
    # (non-integer and integer fs, odd and even windows) the peaks are within a few samples of the
    # R peaks (they were about wlen/2 late)
    for fs, wlen in ((512.3, 51), (250.0, 25), (250.0, 38)):
        x, true = _gmm_ecg(fs)
        r3, half = int(mround(true[3])), int(mround(0.05 * fs))
        idx = peak_det_matched_filter_segment(x, r3 - half, r3 + half, "median", wlen, 5, 50, 1.1, fs, 0)[2]
        d = np.array([idx[np.argmin(np.abs(idx - tp))] - tp for tp in true])[2:-2]
        assert abs(d.mean()) < 3.5
        assert np.abs(d).max() < 4.5  # was: mean 11.6 to 24.3 samples late


def test_adaptive_hr_shapes_short_record_and_rate():
    # item 138: (N,) or (N, 1) input gives the same peaks; fewer than two first-pass peaks use the
    # given rate (was an index error in MATLAB); same peaks as MATLAB (sample 53, 0-based 52)
    from oset.ecg.peak_detection import peak_det_adaptive_hr
    s = np.sin(2 * np.pi * 1.2 * np.arange(1000) / 250) ** 15
    p1, i1 = peak_det_adaptive_hr(s, 1.2, 250)
    p2, i2 = peak_det_adaptive_hr(s[:, None], 1.2, 250)
    assert p1.shape == p2.shape == (1000,) and np.array_equal(i1, i2)
    assert list(peak_det_adaptive_hr(s[:150], 1.2, 250)[1]) == [52]
