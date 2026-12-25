"""Unit tests of adaptive_filter_lms and adaptive_filter_lms_multi_lag (LMS line enhancer): the
residual and the filter output sum to the input, a periodic interference is cancelled from a
broadband signal, tap k sees x[i - delay - k] (impulse response), and a delayed AR model is
identified at the right delay (item 100).
"""

import numpy as np
import pytest

from oset.generic.filters import adaptive_filter_lms, adaptive_filter_lms_multi_lag

pytestmark = pytest.mark.unit


def test_outputs_sum_to_input():
    x = np.random.default_rng(0).standard_normal(300) * 0.1
    e, n = adaptive_filter_lms(x, 3, 8, 0.01)
    np.testing.assert_allclose(e + n, x)
    assert e.shape == n.shape == (300,)


def test_cancels_periodic_interference():
    t = np.arange(4000) / 1000
    s = 0.05 * np.random.default_rng(1).standard_normal(4000)
    x = s + np.sin(2 * np.pi * 50 * t)
    e, _ = adaptive_filter_lms(x, 5, 10, 0.005)
    assert np.std(e[-1000:] - s[-1000:]) < 0.2 * np.std(x)


def test_item100_impulse_reaches_taps_at_delay():
    # impulse at sample 10, delay 3, taps 4, mu = 0: n is non-zero at exactly 13..16 (old code: 16..19)
    x = np.zeros(30)
    x[10] = 1.0
    _, n = adaptive_filter_lms(x, 3, 4, 0.0)
    np.testing.assert_array_equal(np.flatnonzero(n), np.arange(13, 17))
    _, nm = adaptive_filter_lms_multi_lag(x, 3, 3, 4, 0.0)
    np.testing.assert_array_equal(np.flatnonzero(nm[:, 0]), np.arange(13, 17))
    _, nm = adaptive_filter_lms_multi_lag(x, 2, 4, 4, 0.0)
    for j, d in enumerate(range(2, 5)):  # column j is delay mindelay + j
        np.testing.assert_array_equal(np.flatnonzero(nm[:, j]), np.arange(10 + d, 14 + d))


def _ar_lag5():
    # x[i] = 0.5 x[i-5] - 0.3 x[i-6] + v[i]: with delay 3 and 4 taps the optimal taps are [0, 0, 0.5, -0.3]
    rng = np.random.default_rng(3)
    v = rng.standard_normal(20000)
    x = np.zeros_like(v)
    for i in range(len(v)):
        x[i] = v[i] + (0.5 * x[i - 5] if i >= 5 else 0.0) - (0.3 * x[i - 6] if i >= 6 else 0.0)
    return x, v


def _taps_from_output(x, n, delay, taps):
    # least-squares fit of the (slowly varying) taps over the last 3000 samples
    idx = np.arange(len(x) - 3000, len(x))
    X = np.stack([x[idx - delay - k] for k in range(taps)], axis=1)
    return np.linalg.lstsq(X, n[idx], rcond=None)[0]


def test_item100_identifies_delayed_ar_taps():
    x, v = _ar_lag5()
    expected = np.array([0.0, 0.0, 0.5, -0.3])
    e, n = adaptive_filter_lms(x, 3, 4, 0.001)
    np.testing.assert_allclose(_taps_from_output(x, n, 3, 4), expected, atol=0.06)
    assert np.std(e[-3000:] - v[-3000:]) < 0.2  # the residual is the innovation
    _, nm = adaptive_filter_lms_multi_lag(x, 3, 3, 4, 0.001)
    np.testing.assert_allclose(_taps_from_output(x, nm[:, 0], 3, 4), expected, atol=0.06)
    np.testing.assert_allclose(nm[:, 0], n, atol=1e-12)  # one lag: same as adaptive_filter_lms
