"""Regression tests of the v5.1.0 fixes in oset.ecg.peak_detection and oset.ecg.pacing: a flat record, segment or
channel in peak_det_likelihood and peak_det_likelihood_long_recs; parameters given as None in peak_det_likelihood;
fewer than two beats in the matched-filter detectors (peak_det_matched_filter_pwr_env,
peak_det_matched_filter_segment, peak_det_two_stage_matched_filter); no candidate peak in peak_det_amp_threshold;
the half window of peak_det_simple for rates of the form 1/w; the optional QRS offsets of pace_spike_classify.
Mirrored by matlab/tests/unit/test_v510_ecg_peaks_pacing.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
import pytest

from oset.ecg.pacing import pace_spike_classify
from oset.ecg.peak_detection import (
    peak_det_amp_threshold,
    peak_det_intermed,
    peak_det_likelihood,
    peak_det_likelihood_long_recs,
    peak_det_local_search,
    peak_det_matched_filter_pwr_env,
    peak_det_matched_filter_segment,
    peak_det_simple,
    peak_det_two_stage_matched_filter,
)

pytestmark = pytest.mark.unit

FS = 500.0  # Hz


def _ecg(n, positions, amp=1000.0, sigma=5.0):
    # Gaussian R waves (amp uV, sigma samples) at the 0-based positions, plus a small deterministic ripple
    k = np.arange(n)
    x = 5.0 * np.sin(k / 7.0) + 3.0 * np.cos(1.3 * k)
    for p in positions:
        x = x + amp * np.exp(-0.5 * ((k - p) / sigma) ** 2)
    return x


def _one_beat():
    # 0.6 s at 500 Hz with one Gaussian beat (sigma 10 ms) at 0.3 s, and the beat template over +/- 25 samples
    k = np.arange(300)
    x = np.exp(-0.5 * ((k - 150) / 5.0) ** 2)
    return x, x[125:176]


# ---- peak_det_likelihood, peak_det_likelihood_long_recs (04-01)

def test_likelihood_flat_record_has_no_peaks():
    for value in (0.0, 5.0):
        peaks, idx, cons, lik = peak_det_likelihood(np.full(5000, value), FS)
        assert peaks.shape == (5000,) and not peaks.any()
        assert idx.size == 0 and cons.size == 0
        assert lik.shape == (5000,) and not lik.any()
    # two flat channels
    peaks, idx, cons, lik = peak_det_likelihood(np.zeros((2, 3000)), FS)
    assert peaks.shape == (3000,) and idx.size == 0 and cons.size == 0 and lik.shape == (3000,)


def test_likelihood_flat_channel_beside_an_ecg_channel():
    pos = np.arange(300, 4800, 400)
    x = _ecg(5000, pos)
    _, _, ref, _ = peak_det_likelihood(x, FS)
    assert np.array_equal(ref, pos)
    _, _, cons, lik = peak_det_likelihood(np.vstack([x, np.zeros(5000)]), FS)
    assert np.all(np.isfinite(lik))
    assert np.array_equal(cons, pos)


def test_likelihood_long_recs_flat_segment():
    pos = np.arange(300, 14800, 400)
    x = _ecg(15000, pos)
    _, _, ref, _ = peak_det_likelihood_long_recs(x, FS, 10.0, 0.0)
    assert np.array_equal(ref, pos)
    y = x.copy()
    y[5000:10000] = 0.0  # the second of three 10 s segments... (segments of 5000 samples)
    for pad in (0.0, 1.0):
        peaks, idx, cons, lik = peak_det_likelihood_long_recs(y, FS, 10.0, pad)
        assert peaks.shape == (15000,) and lik.shape == (15000,) and np.all(np.isfinite(lik))
        assert np.array_equal(cons, pos[(pos < 5000) | (pos >= 10000)])
        assert not np.any((idx >= 5000) & (idx < 10000))


# ---- peak_det_likelihood (04-05)

@pytest.mark.parametrize("name", ["PEAK_SIGN", "envelope_to_peak_search_wlen",
                                  "weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC",
                                  "weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC", "weight_OMIT_LOW_SNR_BEATS"])
def test_likelihood_parameter_given_as_none_takes_its_default(name):
    x = _ecg(5000, np.arange(300, 4800, 400))
    ref = peak_det_likelihood(x, FS)
    for empty in (None, []):
        out = peak_det_likelihood(x, FS, {name: empty})
        for a, b in zip(ref, out):
            assert np.array_equal(a, b)


# ---- matched-filter detectors (04-02)

def test_matched_filter_detectors_with_one_beat():
    x, tm = _one_beat()
    rr_c, rr, idx, env = peak_det_matched_filter_pwr_env(x, tm[::-1], "median", 25, 5, 50, 1.2, 500)
    assert idx.size == 1 and abs(int(idx[0]) - 150) <= 2
    assert rr_c.shape == (0,) and rr.shape == (0,) and env.shape == (300,)
    rr_c, rr, idx, env = peak_det_matched_filter_pwr_env(x, tm[::-1], "median", 25, 5, 50, 1.2, 500, "NON-CAUSAL")
    assert idx.size == 1 and rr_c.shape == (0,) and rr.shape == (0,)
    rr_c, rr, idx = peak_det_matched_filter_segment(x, 125, 175, "median", 25, 5, 50, 1.2, 500)
    assert idx.size == 1 and abs(int(idx[0]) - 150) <= 2
    assert rr_c.shape == (0,) and rr.shape == (0,)
    idx, rr_c, idx_c, rr_rule = peak_det_two_stage_matched_filter(
        x, tm[::-1], tm[10:41][::-1], "median", 25, 9, 5, 50, 1.2, 500)
    assert idx.size == 1 and abs(int(idx[0]) - 150) <= 2
    assert np.array_equal(idx_c, idx)
    assert rr_c.shape == (0,) and rr_rule.shape == (0,)


def test_matched_filter_detectors_without_a_beat():
    _, tm = _one_beat()
    x = np.zeros(300)
    rr_c, rr, idx, env = peak_det_matched_filter_pwr_env(x, tm[::-1], "median", 25, 5, 50, 1.2, 500)
    assert idx.size == 0 and rr_c.shape == (0,) and rr.shape == (0,) and not env.any()
    idx, rr_c, idx_c, rr_rule = peak_det_two_stage_matched_filter(
        x, tm[::-1], tm[10:41][::-1], "median", 25, 9, 5, 50, 1.2, 500)
    assert idx.size == 0 and idx_c.size == 0 and rr_c.shape == (0,) and rr_rule.shape == (0,)


def test_matched_filter_detectors_with_two_beats_unchanged():
    k = np.arange(800)
    x = np.exp(-0.5 * ((k - 200) / 5.0) ** 2) + np.exp(-0.5 * ((k - 600) / 5.0) ** 2)
    tm = x[175:226]
    rr_c, rr, idx, _ = peak_det_matched_filter_pwr_env(x, tm[::-1], "median", 25, 5, 50, 1.2, 500)
    assert np.array_equal(idx, [200, 600]) and np.array_equal(rr, [400.0]) and np.array_equal(rr_c, [400.0])


# ---- peak_det_amp_threshold (04-03)

@pytest.mark.parametrize("level", ["MAX", "MEDIAN", "MEAN"])
def test_amp_threshold_without_candidate(level):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        peaks, idx = peak_det_amp_threshold(np.zeros(100), 0.01, 0.3, None, level)
    assert peaks.shape == (100,) and not peaks.any()
    assert idx.shape == (0,) and np.issubdtype(idx.dtype, np.integer)


# ---- peak_det_simple and its callers (04-04)

@pytest.mark.parametrize("w", [186, 198, 210, 234, 246, 372, 100, 187])
def test_simple_half_window_of_a_rate_one_over_w(w):
    # two samples exactly floor(w/2) apart: the smaller one lies inside the window of the larger
    h = w // 2
    x = np.zeros(4 * w)
    x[w] = 1.0
    x[w + h] = 2.0
    for f in (peak_det_simple, peak_det_local_search):
        _, idx = f(x, 1.0 / w, 1)
        assert np.array_equal(idx, [w + h])
    _, idx = peak_det_amp_threshold(x, 1.0 / w, 0.1, 1)
    assert np.array_equal(idx, [w + h])
    # one sample farther apart: both are peaks
    x = np.zeros(4 * w)
    x[w] = 1.0
    x[w + h + 1] = 2.0
    _, idx = peak_det_simple(x, 1.0 / w, 1)
    assert np.array_equal(idx, [w, w + h + 1])


def test_intermed_half_window():
    x = np.zeros(400)
    x[100] = 1.0
    x[193] = 2.0
    lm = np.zeros(400)
    lm[0] = 1
    out = peak_det_intermed(x, lm, 186, 5, 1, 1)
    assert np.array_equal(np.flatnonzero(out[0]), [193])


# ---- pace_spike_classify (ecg-diagnosis review F3)

def test_pace_spike_late_inside_a_wide_qrs():
    fs = 500.0
    r, q, off = [1000, 1175], [980, 1155], [1050, 1225]  # 0-based; QRS of 140 ms, RR 350 ms
    # 60 ms after the first R peak (in the S wave). Default (no QRS offsets), unchanged: the next beat, 'atrial'
    chamber, beat_of, paced = pace_spike_classify([1030], r, fs, qrs_onsets=q)
    assert chamber == ["atrial"] and beat_of.tolist() == [1] and paced == [None, "atrial"]
    # with the QRS offsets: inside the QRS of beat 1, attached to no beat
    chamber, beat_of, paced = pace_spike_classify([1030], r, fs, qrs_onsets=q, qrs_offsets=off)
    assert chamber == ["unknown"] and beat_of.tolist() == [-1] and paced == [None, None]
    # the offset itself is still inside; one sample later is outside
    assert pace_spike_classify([1050], r, fs, qrs_onsets=q, qrs_offsets=off)[1].tolist() == [-1]
    assert pace_spike_classify([1051], r, fs, qrs_onsets=q, qrs_offsets=off)[1].tolist() == [1]
    # R peaks only (no QRS onsets): the offsets alone bound the QRS
    assert pace_spike_classify([1030], r, fs, qrs_offsets=off)[1].tolist() == [-1]
    # an unknown offset (NaN or None) leaves the default behavior for that beat
    assert pace_spike_classify([1030], r, fs, qrs_onsets=q, qrs_offsets=[np.nan, 1225])[1].tolist() == [1]
    assert pace_spike_classify([1030], r, fs, qrs_onsets=q, qrs_offsets=[None, 1225])[1].tolist() == [1]
    # spikes outside every QRS are not affected by the offsets
    spikes = [900, 975, 983, 995, 1150]
    a = pace_spike_classify(spikes, r, fs, qrs_onsets=q)
    b = pace_spike_classify(spikes, r, fs, qrs_onsets=q, qrs_offsets=off)
    assert a[0] == b[0] and a[1].tolist() == b[1].tolist() and a[2] == b[2]
    with pytest.raises(ValueError):
        pace_spike_classify([1030], r, fs, qrs_offsets=[1050])
