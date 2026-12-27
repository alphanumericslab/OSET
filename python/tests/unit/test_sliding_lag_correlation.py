"""Unit tests of sliding_lag_correlation: the delay of a delayed, scaled copy is recovered with a correlation of 1,
a delay that changes along the record is followed, the correlation does not depend on gains or (with remove_mean)
offsets, constant segments give 0, vectors of any orientation, and input validation. Mirrored by
matlab/tests/unit/test_sliding_lag_correlation.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.generic.noise import bandlimited_noise_gen
from oset.generic.random import rng
from oset.generic.statistics import sliding_lag_correlation

pytestmark = pytest.mark.unit


def _noise(n=6000):
    rng(7)
    return bandlimited_noise_gen(n, 100.0, 0.5, 5.0)


def test_piecewise_delay_and_gain():
    # y is x delayed by 12 samples in the first half and advanced by 8 in the second, with a gain of 7
    x = _noise()
    y = 7 * np.concatenate([np.roll(x, 12)[:3000], np.roll(x, -8)[3000:]])
    corr, lag = sliding_lag_correlation(x, y, 401, 30)
    assert corr.shape == lag.shape == (6000,) and lag.dtype.kind == "i"
    assert np.all(lag[300:2700] == 12) and np.all(lag[3300:5700] == -8)
    assert np.min(corr[300:2700]) > 1 - 1e-9 and np.max(np.abs(corr)) <= 1


def test_sign_and_offsets():
    x = _noise(3000)
    y = np.concatenate([np.zeros(5), x[:-5]])
    c0, l0 = sliding_lag_correlation(x, y, 201, 10)
    # an inverted copy has the correlation -1 at the same lag; offsets have no effect with remove_mean
    c1, l1 = sliding_lag_correlation(x + 100, -2 * y - 50, 201, 10)
    assert np.all(l0[200:-200] == 5) and np.array_equal(l1[200:-200], l0[200:-200])
    assert np.allclose(c1[200:-200], -c0[200:-200], atol=1e-6)
    # without the mean removal, the offsets dominate and the correlation is near +-1 at every lag
    c2, _ = sliding_lag_correlation(x + 100, y + 100, 201, 10, False)
    assert np.min(c2[200:-200]) > 0.999
    # zero-mean signals: the two definitions nearly agree over long windows
    c3, l3 = sliding_lag_correlation(x, y, 1001, 10, False)
    assert np.all(l3[600:-600] == 5) and np.min(c3[600:-600]) > 1 - 1e-9


def test_even_window_orientation_and_zero_lag():
    x = _noise(1000)
    y = _noise(1000)[::-1].copy()
    a = sliding_lag_correlation(x, y, 100, 4)
    b = sliding_lag_correlation(x.reshape(-1, 1), y.reshape(1, -1), 101, 4)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    # max_lag 0: the sliding correlation coefficient, checked against a direct computation
    c, lag = sliding_lag_correlation(x, y, 101, 0)
    assert not lag.any()
    assert c[500] == pytest.approx(np.corrcoef(x[450:551], y[450:551])[0, 1], abs=1e-9)
    assert c[10] == pytest.approx(np.corrcoef(x[:61], y[:61])[0, 1], abs=1e-9)  # truncated window


def _two_pass(x, y, wlen, max_lag):
    """Correlation of largest magnitude over the lags, with the mean of each segment removed explicitly."""
    n, half = x.size, wlen // 2
    corr = np.zeros(n)
    for k in range(-max_lag, max_lag + 1):
        shifted = np.zeros(n)
        shifted[max(0, -k):n - max(0, k)] = y[max(0, k):n + min(0, k)]
        for i in range(n):
            a, b = (v[max(0, i - half):i + half + 1] for v in (x, shifted))
            a, b = a - a[0], b - b[0]
            a, b = a - a.mean(), b - b.mean()
            r = a @ b / np.sqrt((a @ a) * (b @ b))
            corr[i] = r if abs(r) > abs(corr[i]) else corr[i]
    return corr


def test_offsets_steps_and_drifts_keep_the_precision():
    g = np.random.default_rng(4)
    x = g.standard_normal(1000)
    t = np.arange(x.size)
    # a signal is fully correlated with itself at lag 0
    for base in (0.0, 1e7, 1e8, 1e8 * (t > 420), 1e5 * t):
        corr, _ = sliding_lag_correlation(x + base, x + base, 51, 0)
        assert np.min(corr) > 1 - 1e-12
    # below the resolution of the samples (2 at 1e16, for a standard deviation of 1e-3), nothing is left to correlate
    assert not sliding_lag_correlation(1e-3 * x + 1e16, 1e-3 * x + 1e16, 51, 0)[0].any()
    # against the explicit removal of the mean of each segment
    x = x[:300]
    t = t[:300]
    y = np.roll(x, 3) + 0.3 * g.standard_normal(300)
    for bx, by in ((0.0, 0.0), (1e8, -1e7), (1e8 * (t > 120), 1e7 * (t > 200)), (1e5 * t, -3e4 * t),
                   (1e8 * (t == 150), 0.0)):
        corr, _ = sliding_lag_correlation(x + bx, y + by, 41, 4)
        assert np.allclose(corr, _two_pass(x + bx, y + by, 41, 4), rtol=0, atol=1e-10)


def test_constant_segments_give_zero():
    x = _noise(2000)
    y = x.copy()
    y[800:1200] = 3.0
    corr, lag = sliding_lag_correlation(x, y, 51, 5)
    assert not corr[840:1160].any() and not lag[840:1160].any()
    assert np.all(np.isfinite(corr))
    corr, _ = sliding_lag_correlation(np.zeros(100), np.zeros(100), 11, 3)
    assert not corr.any()


def test_bad_input():
    x = np.arange(50.0)
    for args in ((x, x[:-1], 11, 3), (x, x, 0, 3), (x, x, 51, 3), (x, x, 11.5, 3), (x, x, 11, -1), (x, x, 11, 50),
                 (x, x, 11, 2.5)):
        with pytest.raises(ValueError):
            sliding_lag_correlation(*args)
