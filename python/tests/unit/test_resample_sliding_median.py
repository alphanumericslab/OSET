"""Unit tests of resample_sliding_median: a hand-computed case, the output grid, outliers and a gap in an
irregularly sampled sinusoid, NaN samples, unsorted and repeated times, a uniform input, orientation and input
validation. Mirrored by matlab/tests/unit/test_resample_sliding_median.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.generic.resampling import resample_sliding_median

pytestmark = pytest.mark.unit


def test_hand_computed():
    y, ty, count = resample_sliding_median([1.0, 2.0, 50.0, 3.0, 4.0], [0.0, 0.4, 0.5, 0.6, 2.0], 1.0, 1.5)
    assert y.tolist() == [2.5, 3.0, 4.0] and ty.tolist() == [0.0, 1.0, 2.0] and count.tolist() == [4, 3, 1]
    assert count.dtype.kind == "i"
    # closed window: samples at exactly wlen / 2 are included
    y, ty, count = resample_sliding_median([1.0, 3.0, 5.0], [0.0, 1.0, 2.0], 1.0, 2.0)
    assert y.tolist() == [2.0, 3.0, 4.0] and count.tolist() == [2, 3, 2]
    # a window shorter than the grid interval: only the samples near the grid are used
    y, _, count = resample_sliding_median([1.0, 9.0, 3.0], [0.0, 0.5, 1.0], 1.0, 0.2)
    assert y.tolist() == [1.0, 3.0] and count.tolist() == [1, 1]


def test_grid():
    tx = np.array([10.0, 10.3, 11.0, 12.9, 13.0])
    _, ty, _ = resample_sliding_median(np.ones(5), tx, 0.5, 1.0)
    assert np.allclose(ty, 10 + 0.5 * np.arange(7)) and ty[0] == 10.0
    # the span is a multiple of dt up to rounding: the last grid point is kept
    _, ty, _ = resample_sliding_median(np.ones(2), [0.0, 0.3], 0.1, 0.1)
    assert ty.size == 4
    _, ty, _ = resample_sliding_median(np.ones(2), [0.0, 0.29], 0.1, 0.1)
    assert ty.size == 3
    y, ty, count = resample_sliding_median([7.0], [3.0], 1.0, 1.0)  # one sample
    assert y.tolist() == [7.0] and ty.tolist() == [3.0] and count.tolist() == [1]


def test_closed_window_at_any_time_origin():
    # Decimal steps: the samples at exactly wlen / 2 are included whatever the origin of the times
    x = np.arange(6.0)
    for origin in (0, 1, 100, -100, 86400, 1.7e9):
        y, ty, count = resample_sliding_median(x, origin + 0.1 * x, 0.1, 0.2)
        assert y.tolist() == [0.5, 1.0, 2.0, 3.0, 4.0, 4.5] and count.tolist() == [2, 3, 3, 3, 3, 2], origin
        assert ty.size == 6 and ty[0] == origin
        # repeated observations at the edge of a window all count
        _, _, count = resample_sliding_median(np.r_[x, 9.0], origin + 0.1 * np.r_[x, 3], 0.1, 0.2)
        assert count.tolist() == [2, 3, 4, 4, 4, 2], origin
        # a sample outside the window by more than the resolution of the times is not included
        outside = 0.1 + 20 * np.spacing(max(abs(origin), 1.0))
        _, _, count = resample_sliding_median([1.0, 2.0], [origin, origin + outside], 1.0, 0.2)
        assert count.tolist() == [1], origin
        # nor is an output time beyond the last sample
        _, ty, _ = resample_sliding_median([1.0, 2.0], [origin, origin + 0.2 - (outside - 0.1)], 0.1, 0.2)
        assert ty.size == 2, origin


def test_outliers_and_gap():
    g = np.random.default_rng(9)
    tx = np.sort(g.uniform(0, 100, 2000))
    x = np.sin(tx / 10)
    x[::50] = 100  # isolated outliers
    keep = (tx < 40) | (tx > 50)
    y, ty, count = resample_sliding_median(x[keep], tx[keep], 0.5, 1.0)
    gap = (ty > 40.6) & (ty < 49.4)
    ok = np.isfinite(y)
    assert np.isnan(y[gap]).all() and np.all(count[gap] == 0) and np.array_equal(ok, count > 0)
    assert np.max(np.abs(y[ok] - np.sin(ty[ok] / 10))) < 0.1  # no trace of the outliers
    assert np.mean(ok) > 0.85


def test_nan_unsorted_and_repeated_times():
    tx = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2])
    x = np.array([1.0, np.nan, 2.0, 3.0, np.nan, 4.0, 5.0])
    y, ty, count = resample_sliding_median(x, tx, 0.6, 0.5)
    assert y.tolist() == [1.0, 2.5, 4.5] and count.tolist() == [1, 2, 2]
    order = [4, 0, 6, 2, 5, 1, 3]
    y2, ty2, count2 = resample_sliding_median(x[order], tx[order], 0.6, 0.5)
    assert np.array_equal(y, y2) and np.array_equal(ty, ty2) and np.array_equal(count, count2)
    # samples at the same instant all count
    y, _, count = resample_sliding_median([1.0, 2.0, 6.0, 4.0], [0.0, 0.0, 0.0, 1.0], 1.0, 0.5)
    assert y.tolist() == [2.0, 4.0] and count.tolist() == [3, 1]
    # all the samples missing
    y, ty, count = resample_sliding_median([np.nan, np.nan], [0.0, 1.0], 0.5, 1.0)
    assert np.isnan(y).all() and ty.size == 3 and not count.any()


def test_uniform_input_and_orientation():
    tx = np.arange(50) / 10
    x = np.cos(tx)
    y, ty, count = resample_sliding_median(x, tx, 0.1, 0.05)  # one sample per window: the input itself
    assert np.array_equal(y, x) and np.allclose(ty, tx) and np.all(count == 1)
    a = resample_sliding_median(x, tx, 0.25, 0.5)
    b = resample_sliding_median(x.reshape(-1, 1), tx.reshape(1, -1), 0.25, 0.5)
    assert all(np.array_equal(u, v) for u, v in zip(a, b)) and a[0].ndim == 1


def test_bad_input():
    x, tx = np.ones(5), np.arange(5.0)
    for args in ((x[:4], tx, 1.0, 1.0), ([], [], 1.0, 1.0), (x, np.r_[tx[:4], np.nan], 1.0, 1.0),
                 (x, np.r_[tx[:4], np.inf], 1.0, 1.0), (x, tx, 0.0, 1.0), (x, tx, -1.0, 1.0), (x, tx, 1.0, 0.0)):
        with pytest.raises(ValueError):
            resample_sliding_median(*args)
