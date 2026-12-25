"""Event stacking, SNR and averaging tools (0-based indexes)."""

import numpy as np
import pytest

from oset.generic.events import event_snr, event_stacker, robust_weighted_average

pytestmark = pytest.mark.unit


def test_event_stacker_uses_zero_based_indexes():
    x = np.arange(20.0)
    st, nz = event_stacker(x, [0, 10, 19], 5)
    np.testing.assert_array_equal(st[1], [8, 9, 10, 11, 12])
    np.testing.assert_array_equal(st[0], [0, 0, 0, 1, 2])
    np.testing.assert_array_equal(nz, [3, 5, 3])
    st, _ = event_stacker(x, [10], [1, 3])
    np.testing.assert_array_equal(st[0], [9, 10, 11, 12, 13])
    with pytest.warns(UserWarning):
        assert event_stacker(x, [10], 4)[0].shape == (1, 5)
    with pytest.raises(ValueError):
        event_stacker(np.ones((2, 5)), [1], 3)


def test_robust_weighted_average():
    rng = np.random.default_rng(0)
    beat = np.sin(np.linspace(0, np.pi, 50))
    x = beat + 0.05 * rng.standard_normal((30, 50))
    x[3] += 2 * rng.standard_normal(50)  # one very noisy beat
    mn, _vr, _md, _vr_md, _best, _vr_best, idx = robust_weighted_average(x)
    assert np.std(mn - beat) < 0.03 and idx != 3 and isinstance(idx, int)
    one = robust_weighted_average(beat[None, :])
    assert one[-1] == 0 and np.all(one[1] == 0)
    # 2026: 1-D outputs for a single ensemble too (they were 1 x T)
    assert [np.shape(v) for v in one[:6]] == [(50,)] * 6 and np.array_equal(one[0], beat)
    # item 109: beats with zero residual variance (identical, exactly representable) gave NaN weights
    b = np.array([1.0, 2.0, 3.0, 4.0])
    out = robust_weighted_average(np.tile(b, (3, 1)))
    np.testing.assert_array_equal(out[0], b)
    np.testing.assert_array_equal(out[2], b)
    out = robust_weighted_average(np.vstack([b, b, b + [0, 1, 0, 2]]))  # two beats equal to the median
    np.testing.assert_allclose(out[2], b, atol=1e-12)
    out = robust_weighted_average(np.zeros((3, 4)))
    np.testing.assert_array_equal(out[0], np.zeros(4))
    np.testing.assert_array_equal(out[2], np.zeros(4))


def test_robust_weighted_average_omitnan():
    # nan_flag='omitnan' (from Sajjad Karimi's staging version): NaN samples are missing data
    rng = np.random.default_rng(2)
    beat = np.sin(np.linspace(0, np.pi, 30))
    x = beat + 0.05 * rng.standard_normal((6, 30))
    # Without NaN, both settings agree
    out1 = robust_weighted_average(x)
    out2 = robust_weighted_average(x, "omitnan")
    for a, b in zip(out1[:6], out2[:6]):
        np.testing.assert_allclose(b, a, rtol=0, atol=1e-12)
    assert out2[6] == out1[6]
    # Partial NaN rows: the weights are renormalised over the available ensembles
    xn = x.copy()
    xn[1, :5] = np.nan
    xn[3, 19] = np.nan
    xn[:, 29] = np.nan
    mn, vr_mn, md, *_ = robust_weighted_average(xn, "omitnan")
    assert np.all(np.isfinite(mn[:29])) and np.all(np.isfinite(md[:29]))
    assert np.isnan(mn[29]) and np.isnan(md[29]) and np.isnan(vr_mn[29])
    assert np.max(np.abs(mn[:29] - beat[:29])) < 0.1
    # The staging version returned zeros when one ensemble was all NaN; it is now excluded
    xa = x.copy()
    xa[2] = np.nan
    mn, _, md, _, _, _, idx = robust_weighted_average(xa, "omitnan")
    ref = robust_weighted_average(x[[0, 1, 3, 4, 5]])
    np.testing.assert_allclose(mn, ref[0], rtol=0, atol=1e-12)
    np.testing.assert_allclose(md, ref[2], rtol=0, atol=1e-12)
    assert idx == ref[6] + (ref[6] >= 2)
    # Default unchanged: a NaN propagates
    assert np.all(np.isnan(robust_weighted_average(xn)[0]))
    with pytest.raises(ValueError):
        robust_weighted_average(x, "skipnan")


def test_robust_weighted_average_no_ensemble():
    # matlab_issues item 187: N = 0 gave IndexError; empty outputs as in MATLAB, so event_snr
    # works with no peaks
    out = robust_weighted_average(np.zeros((0, 7)))
    assert [np.shape(v) for v in out[:6]] == [(0, 7)] * 6
    assert out[6].size == 0
    snr_md, snr_mn, mean_beat, median_beat, stacked, *_ = event_snr(np.ones(200), [], 11)
    assert snr_md.size == 0 and snr_mn.size == 0 and stacked.shape == (0, 11)
    assert mean_beat.shape == median_beat.shape == (0, 11)


def test_events_snr():
    rng = np.random.default_rng(1)
    peaks = np.arange(50, 950, 100)
    x = np.zeros(1000)
    for p in peaks:
        x[p - 10:p + 11] += np.hanning(21)
    x += 0.01 * rng.standard_normal(1000)
    snr_md, snr_mn, _mean_beat, *_ = event_snr(x, peaks, 41)
    assert snr_md.shape == snr_mn.shape == (len(peaks),) and np.all(snr_mn > 20)
    assert event_snr(x, peaks, 41, 3)[0].shape == (len(peaks),)
