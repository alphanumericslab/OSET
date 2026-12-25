"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_variants.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.beats.avg_beat_trimmed_multilead import avg_beat_trimmed_multilead
from oset.ecg.beats.beat_select_similar import beat_select_similar
from oset.generic.filters.baseline_knot_lines import baseline_knot_lines


def test_trimmed_mean_lies_between_mean_and_median():
    n_beats = 5                     # count, beats
    peak_values = [1.0, 2.0, 3.0, 4.0, 100.0]   # a.u., the beats' values at their peaks (one outlier)
    mean_value = 22.0               # a.u., the mean of the five
    median_value = 3.0              # a.u., their median (and the 20 % trimmed mean)
    x = np.zeros((1, 100))
    peaks = [10, 30, 50, 70, 90]
    for k, p in enumerate(peaks):
        x[0, p] = peak_values[k]
    avg0, cover = avg_beat_trimmed_multilead(x, peaks, 2, 2, trim=0.0)
    assert avg0[0, 2] == pytest.approx(mean_value) and cover.tolist() == [n_beats] * n_beats   # trim 0: the mean
    avg2, _ = avg_beat_trimmed_multilead(x, peaks, 2, 2, trim=0.2)
    assert avg2[0, 2] == pytest.approx(median_value)                                # 1 cut from each end
    avg4, _ = avg_beat_trimmed_multilead(x, peaks, 2, 2, trim=0.49)
    assert avg4[0, 2] == pytest.approx(median_value)                                # the median
    with pytest.raises(ValueError):
        avg_beat_trimmed_multilead(x, peaks, 2, 2, trim=0.5)


def test_baseline_knot_lines_removes_piecewise_linear_drift():
    n = 1000                        # samples, signal length
    first_knot, last_knot = 100, 700    # samples, the outer knots
    knot_gap = 300.0                # samples, distance between knots
    level0, level2 = 50.0, 80.0     # a.u., the drift at the outer knots
    slope_before = -80.0            # a.u. per 300 samples, the drift's slope before the first knot
    slope_after = 110.0             # a.u. per 300 samples, after the last knot
    beat_from, beat_to = 250, 260   # samples, a "beat" between the knots
    offset = 7.0                    # a.u., a constant level
    one_knot = [5]                  # samples, a single knot
    t = np.arange(n, dtype=float)
    knots = np.array([100, 400, 700])
    level1 = -30.0                  # a.u., the drift at the middle knot
    drift = np.interp(t, knots, [level0, level1, level2])
    drift[t < first_knot] = level0 + (slope_before / knot_gap) * (t[t < first_knot] - first_knot)
    drift[t > last_knot] = level2 + (slope_after / knot_gap) * (t[t > last_knot] - last_knot)
    sig = np.zeros(n)
    sig[beat_from:beat_to] = 500.0                             # a "beat" between the knots
    y, base = baseline_knot_lines(np.vstack([sig + drift, 2 * (sig + drift)]), knots)
    assert np.allclose(base[0], drift) and np.allclose(y[0], sig) and np.allclose(y[1], 2 * sig)
    y1, _ = baseline_knot_lines(sig + offset, one_knot)        # one knot: a constant level
    assert np.allclose(y1, sig)


def test_beat_select_similar_drops_a_disturbed_beat():
    n = 3000                        # samples, signal length
    noise_uv = 5.0                  # µV, SD of the white noise
    qrs_half = 20                   # samples, half the QRS (a Hann window of 40 samples)
    qrs_len = 40                    # samples, the QRS window
    t_from, t_to = 60, 140          # samples, the T window after the R peak
    t_len = 80                      # samples, its length
    t_uv = 200.0                    # µV, T amplitude
    jump_uv = 600.0                 # µV, the baseline jump on one ST-T
    bad = 3                         # index, the disturbed beat
    pre, post = 50, 150             # samples, the beat window around the R peak
    rng = np.random.default_rng(1)
    first_r, last_r, rr = 200, 2800, 300    # samples, R peaks every 300 samples up to (not including) last_r
    pos = np.arange(first_r, last_r, rr)
    x = noise_uv * rng.standard_normal((2, n))
    for p in pos:
        x[:, p - qrs_half:p + qrs_half] += np.hanning(qrs_len) * 1000.0
        x[:, p + t_from:p + t_to] += np.hanning(t_len) * t_uv
    x[:, pos[bad] + t_from:pos[bad] + t_to] += jump_uv * np.linspace(0, 1, t_len)    # a baseline jump on one ST-T
    keep, _corr, rel = beat_select_similar(x, pos, pre, post)
    assert keep.tolist() == [i != bad for i in range(pos.size)] and rel[bad] > 0.5
    keep, _, _ = beat_select_similar(x, pos[:1], pre, post, min_corr=1.1)               # min_keep
    assert keep.tolist() == [True]
