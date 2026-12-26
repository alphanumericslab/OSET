"""Unit tests of exponential_fit_sliding: the rate and the fit of an exact exponential (causal and centered
windows), where the output is NaN, a change of rate, multiplicative noise, orientation and input validation.
Mirrored by matlab/tests/unit/test_exponential_fit_sliding.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.generic.modeling import exponential_fit_sliding

pytestmark = pytest.mark.unit


def test_exact_exponential():
    t = np.arange(100) / 10  # s
    x = 3 * np.exp(-0.4 * t)
    for causal, valid in ((True, slice(10, 100)), (False, slice(5, 95))):
        rate, fit = exponential_fit_sliding(x, 11, 10.0, causal)
        ok = np.isfinite(rate)
        assert rate.shape == (100,) and fit.shape == (100,)
        assert np.array_equal(np.flatnonzero(ok), np.arange(100)[valid]) and np.array_equal(ok, np.isfinite(fit))
        assert np.allclose(rate[ok], -0.4, rtol=1e-10) and np.allclose(fit[ok], x[ok], rtol=1e-10)


def test_defaults_and_even_centered_window():
    x = 2.0 ** np.arange(20)  # doubles at every sample
    rate, fit = exponential_fit_sliding(x, 2)
    assert np.isnan(rate[0]) and np.allclose(rate[1:], np.log(2)) and np.allclose(fit[1:], x[1:])
    # an even centered window is increased by one
    even, _ = exponential_fit_sliding(x, 4, 1.0, False)
    odd, _ = exponential_fit_sliding(x, 5, 1.0, False)
    assert np.array_equal(even, odd, equal_nan=True) and np.count_nonzero(np.isnan(even)) == 4
    # the whole record as one window
    rate, _ = exponential_fit_sliding(x, 20)
    assert np.count_nonzero(np.isfinite(rate)) == 1 and np.isclose(rate[-1], np.log(2))


def test_change_of_rate():
    fs = 50.0
    t = np.arange(600) / fs
    x = np.where(t < 6, np.exp(0.5 * t), np.exp(3.0) * np.exp(-1.5 * (t - 6)))  # growth, then decay
    causal, _ = exponential_fit_sliding(x, 51, fs)
    centered, _ = exponential_fit_sliding(x, 51, fs, False)
    assert np.allclose(causal[50:300], 0.5) and np.allclose(causal[351:], -1.5)
    assert np.allclose(centered[25:275], 0.5) and np.allclose(centered[326:575], -1.5)
    # the centered window sees the change half a window earlier than the causal one
    assert np.argmax(centered < -0.5) + 25 == np.argmax(causal < -0.5)


def test_multiplicative_noise():
    g = np.random.default_rng(0)
    fs = 100.0
    t = np.arange(4000) / fs
    x = 5 * np.exp(-0.2 * t) * np.exp(0.05 * g.standard_normal(t.size))
    rate, fit = exponential_fit_sliding(x, 1001, fs, False)
    ok = np.isfinite(rate)
    assert abs(np.mean(rate[ok]) + 0.2) < 0.005 and np.std(rate[ok]) < 0.01
    assert np.max(np.abs(fit[ok] / (5 * np.exp(-0.2 * t[ok])) - 1)) < 0.02


def test_orientation():
    x = np.exp(0.1 * np.arange(30))
    a = exponential_fit_sliding(x, 5)
    for v in (x.reshape(1, -1), x.reshape(-1, 1), list(x)):
        b = exponential_fit_sliding(v, 5)
        assert np.array_equal(a[0], b[0], equal_nan=True) and np.array_equal(a[1], b[1], equal_nan=True)


def test_bad_input():
    x = np.exp(0.1 * np.arange(30))
    for args in ((np.r_[x, 0.0], 5), (-x, 5), (np.r_[x, np.nan], 5), ([], 5), (x, 1), (x, 31), (x, 5.5),
                 (x, 30, 1.0, False), (x, 5, 0.0), (x, 5, -1.0)):
        with pytest.raises(ValueError):
            exponential_fit_sliding(*args)
