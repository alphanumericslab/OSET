"""Regression tests of the fixes of the independent pre-release review (2026-12-24, items 08 to 14): the refinement
rounds of peak_det_local_search without an RR interval, the exact minimum pair count of masked_lag_correlation, the
trim count of trimmed_filter, a constant trial in emg_onset, the header and payload checks of read_binary_signal, the
permutation check of sqi_rank_voting and the help example of ppg_interval_features. Mirrored by
matlab/tests/unit/test_review_fixes_misc.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import struct
import warnings

import numpy as np
import pytest
from _signals import ecg_like

from oset.ecg.peak_detection import peak_det_likelihood, peak_det_local_search
from oset.emg.emg_onset import emg_onset
from oset.generic.filters.trimmed_filter import trimmed_filter
from oset.generic.statistics.masked_lag_correlation import masked_lag_correlation
from oset.io import read_binary_signal, write_binary_signal
from oset.ppg import ppg_interval_features
from oset.sqi.sqi_rank_voting import sqi_rank_voting

# ------------------------------------------------------------------------------------------------------------------
# 08 peak_det_local_search: the refinement rounds stop without an RR interval


@pytest.mark.parametrize("num_rounds", [1, 2, 3])
@pytest.mark.parametrize("impulses", [[], [500], [200, 500]], ids=["zero", "one", "two"])
def test_peak_det_local_search_rounds_without_rr_interval(impulses, num_rounds):
    # zero (all-zero input), one and two unit impulses in 1000 samples, initial rate 1.2 beats per 500 samples
    x = np.zeros(1000)
    x[impulses] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no empty-median warning either
        peaks, idx = peak_det_local_search(x, 1.2 / 500, None, num_rounds)
    np.testing.assert_array_equal(idx, impulses)
    expected = np.zeros(1000)
    expected[impulses] = 1.0
    np.testing.assert_array_equal(peaks, expected)


# ------------------------------------------------------------------------------------------------------------------
# 09 masked_lag_correlation: a lag leaving exactly min_pairs sample pairs is evaluated


@pytest.mark.parametrize("min_pairs, ok", [(3, True), (4, True), (5, False)])
def test_masked_lag_correlation_exact_minimum_pairs(min_pairs, ok):
    # lag 2 of 0..5: the 4 pairs [0, 1, 2, 3] / [2, 3, 4, 5], correlation 1
    c, lag = masked_lag_correlation(range(6), 100, [2], band_hz=None, tol_pct=0, min_samples_ms=0,
                                    min_pairs=min_pairs)
    if ok:
        np.testing.assert_allclose(c, [1.0])
        np.testing.assert_array_equal(lag, [2])
    else:
        assert np.isnan(c).all() and np.isnan(lag).all()


def test_masked_lag_correlation_one_of_four_pairs_masked():
    mask = np.zeros(6, dtype=bool)
    mask[0] = True  # the pair (0, 2) is masked: 3 pairs left
    c, lag = masked_lag_correlation(range(6), 100, [2], band_hz=None, tol_pct=0, min_samples_ms=0, min_pairs=4,
                                    mask=mask)
    assert np.isnan(c).all() and np.isnan(lag).all()
    c, lag = masked_lag_correlation(range(6), 100, [2], band_hz=None, tol_pct=0, min_samples_ms=0, min_pairs=3,
                                    mask=mask)
    np.testing.assert_allclose(c, [1.0])
    np.testing.assert_array_equal(lag, [2])


# ------------------------------------------------------------------------------------------------------------------
# 10 trimmed_filter: alpha is a non-negative integer with 2*alpha < wlen


@pytest.mark.parametrize("mode", ["trmean", "wmedian"])
@pytest.mark.parametrize("alpha", [-1, 1.5, np.nan, np.inf])
def test_trimmed_filter_rejects_invalid_alpha(mode, alpha):
    with pytest.raises(ValueError, match="non-negative integer"):
        trimmed_filter([1.0, 2, 3, 4, 5], mode, 5, alpha, np.ones(5))


@pytest.mark.parametrize("mode", ["trmean", "wmedian"])
@pytest.mark.parametrize("wlen", [5, 6])
def test_trimmed_filter_rejects_alpha_of_half_the_window(mode, wlen):
    # the smallest invalid alpha, ceil(wlen / 2)
    with pytest.raises(ValueError, match="half the window"):
        trimmed_filter(np.arange(9.0), mode, wlen, (wlen + 1) // 2, np.ones(wlen))


@pytest.mark.parametrize("value", [3.0, -2.5])
@pytest.mark.parametrize("wlen", [5, 6])
def test_trimmed_filter_preserves_a_constant_signal(value, wlen):
    # alpha = 0 and the largest valid alpha, (wlen - 1) // 2; integral floats are accepted
    x = np.full(11, value)
    for alpha in (0, (wlen - 1) // 2, float((wlen - 1) // 2)):
        np.testing.assert_allclose(trimmed_filter(x, "trmean", wlen, alpha), x)
        w = np.zeros(wlen)
        w[int(alpha):wlen - int(alpha)] = 1.0 / (wlen - 2 * int(alpha))  # weights summing to one
        np.testing.assert_allclose(trimmed_filter(x, "wmedian", wlen, alpha, w), x)


# ------------------------------------------------------------------------------------------------------------------
# 11 emg_onset: a constant trial has no onset


@pytest.mark.parametrize("value", [0.0, 2.5, -1.3])
def test_emg_onset_constant_trial_has_no_onset(value):
    with pytest.warns(UserWarning, match="constant"):
        onset_sampl, onset_time = emg_onset(np.full(6000, value), 1000, 30)
    assert np.isnan(onset_sampl) and np.isnan(onset_time)


def test_emg_onset_time_convention_unchanged():
    # rest then activity: the onset time is the MATLAB (1-based) sample number divided by fs
    fs = 1000.0
    rng = np.random.default_rng(0)
    x = 0.05 * rng.standard_normal(6000)
    x[3500:] += rng.standard_normal(2500)
    onset_sampl, onset_time = emg_onset(x, fs, 30)
    assert onset_time == pytest.approx((onset_sampl + 1) / fs)


# ------------------------------------------------------------------------------------------------------------------
# 12 read_binary_signal: cols a finite non-negative integer, payload of exactly 24 + 8*rows*cols bytes


def _raw(tmp_path, fs, rows, cols, samples, suffix=b""):
    p = tmp_path / "case.bin"
    p.write_bytes(struct.pack("<dQd", fs, rows, cols) + struct.pack(f"<{len(samples)}d", *samples) + suffix)
    return p


@pytest.mark.parametrize("extra", range(1, 8))
def test_read_binary_signal_rejects_trailing_bytes(tmp_path, extra):
    x, fs, status = read_binary_signal(_raw(tmp_path, 500.0, 1, 2.0, [1.0, 2.0], b"!" * extra))
    assert (x, fs, status) == (None, 500.0, -1)


@pytest.mark.parametrize("cols", [2.5, np.nan, np.inf, -1.0, -2.0])
def test_read_binary_signal_rejects_invalid_cols(tmp_path, cols):
    x, fs, status = read_binary_signal(_raw(tmp_path, 500.0, 1, cols, [1.0, 2.0]))
    assert (x, fs, status) == (None, 500.0, -1)


def test_read_binary_signal_rejects_fractional_cols(tmp_path):
    # rows 2, cols 1.5: 3 samples, the count rows*cols, but not a matrix
    assert read_binary_signal(_raw(tmp_path, 500.0, 2, 1.5, [1.0, 2.0, 3.0]))[2] == -1


@pytest.mark.parametrize("rows, cols", [(0, 0.0), (1, 0.0), (0, 3.0)])
def test_read_binary_signal_empty_shapes(tmp_path, rows, cols):
    x, fs, status = read_binary_signal(_raw(tmp_path, 250.0, rows, cols, []))
    assert status == 0 and fs == 250.0 and x.shape == (rows, int(cols))


def test_read_binary_signal_multichannel_round_trip(tmp_path):
    x = np.arange(12.0).reshape(3, 4) - 5.5
    p = tmp_path / "x.bin"
    write_binary_signal(x, 360.5, str(p))
    assert p.stat().st_size == 24 + 8 * x.size
    y, fs, status = read_binary_signal(p)
    assert status == 0 and fs == 360.5
    np.testing.assert_array_equal(y, x)


# ------------------------------------------------------------------------------------------------------------------
# 13 sqi_rank_voting: every ranking a complete 0-based permutation


@pytest.mark.parametrize("rankings", [[[1, 2, 3]], [[0, 1, 1]], [[0, 1.5, 2]], [[0, 1, np.nan]], [[0, 1, 2], [2, 1, 3]]],
                         ids=["one-based", "repeated", "fractional", "nan", "second-row"])
def test_sqi_rank_voting_rejects_non_permutations(rankings):
    with pytest.raises(ValueError, match="permutation"):
        sqi_rank_voting(rankings)


def test_sqi_rank_voting_stable_ties():
    # channels 0 and 2 tie (mean position 1.5): the channel order is kept
    ranking, score = sqi_rank_voting([[2, 0, 1], [0, 2, 1]])
    np.testing.assert_array_equal(ranking, [0, 2, 1])
    np.testing.assert_allclose(score, [1.5, 1.5, 3.0])
    # integral floats are valid channel numbers
    np.testing.assert_array_equal(sqi_rank_voting([[1.0, 0.0, 2.0]])[0], [1, 0, 2])


# ------------------------------------------------------------------------------------------------------------------
# 14 ppg_interval_features: the help example (four outputs of peak_det_likelihood, the consensus R-peaks third)


def test_ppg_interval_features_help_example_smoke():
    fs = 250.0
    ecg, r = ecg_like(250, 20, 1.25)  # R-peaks every 200 samples (800 ms)
    t = np.arange(ecg.size)
    ppg = np.zeros(ecg.size)  # synchronous pulse: systolic peak 220 ms, diastolic wave 470 ms after the R-peak
    for b in r:
        ppg += np.exp(-0.5 * ((t - b - 0.22 * fs) / (0.05 * fs)) ** 2)
        ppg += 0.45 * np.exp(-0.5 * ((t - b - 0.47 * fs) / (0.06 * fs)) ** 2)
    _, _, rpeaks, _ = peak_det_likelihood(ecg, fs)  # consensus R-peaks
    assert len(rpeaks) == len(r) and np.max(np.abs(np.asarray(rpeaks) - r)) <= 2
    features, info, positions = ppg_interval_features(ppg, rpeaks, fs, 1)
    named = dict(zip(info["names"], features))
    assert len(features) == 12 and {"onset", "sys_peak", "d_notch"} <= set(positions)
    assert named["pulse_interval_mean"] == pytest.approx(800.0, abs=2 * 1000 / fs)
