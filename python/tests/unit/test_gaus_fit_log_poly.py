"""Unit tests of gaus_fit_log_poly: exact recovery of a noise-free kernel (positive and negative, in s or in
samples), the benefit of the reweighting in noise, a second wave in the segment, the non-Gaussian cases that return
NaN, its use as the starting point of gaus_fit, orientation and input validation. Mirrored by
matlab/tests/unit/test_gaus_fit_log_poly.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.modeling import gaus_fit, gaus_fit_log_poly, gaus_val

pytestmark = pytest.mark.unit

T = np.arange(0, 0.6, 0.002)  # s


def test_exact_kernel():
    for p in ([0.3, 0.04, 0.2], [-0.8, 0.03, 0.3], [1500.0, 0.01, 0.45]):
        est = gaus_fit_log_poly(T, gaus_val(T, p))
        assert est.shape == (3,) and np.allclose(est, p, rtol=1e-9)
    # time in samples, one regression only, another threshold
    n = np.arange(400.0)
    assert np.allclose(gaus_fit_log_poly(n, gaus_val(n, [2.0, 35.0, 180.5]), 0.5, 1), [2.0, 35.0, 180.5], rtol=1e-9)
    # a kernel cut by the edge of the segment
    assert np.allclose(gaus_fit_log_poly(T, gaus_val(T, [1.0, 0.05, 0.02])), [1.0, 0.05, 0.02], rtol=1e-8)


def test_noisy_kernel_and_reweighting():
    g = np.random.default_rng(6)
    p = np.array([-0.8, 0.03, 0.3])
    noise = 0.02 * g.standard_normal((300, T.size))
    x = gaus_val(T, p) + noise
    plain = np.array([gaus_fit_log_poly(T, v, 0.05, 1) for v in x])
    weighted = np.array([gaus_fit_log_poly(T, v, 0.05, 5) for v in x])
    assert np.allclose(weighted.mean(axis=0), p, atol=[0.005, 0.0005, 0.0005])
    # the reweighted fit has a smaller error of the width
    assert np.mean((weighted[:, 1] - p[1]) ** 2) < 0.7 * np.mean((plain[:, 1] - p[1]) ** 2)
    assert np.all(weighted.std(axis=0) < [0.01, 0.0005, 0.0005])


def test_neighboring_wave_is_left_out():
    # a T wave and, earlier in the segment, a smaller P-like wave above the threshold
    x = gaus_val(T, [0.3, 0.04, 0.4]) + gaus_val(T, [0.15, 0.01, 0.1])
    assert np.allclose(gaus_fit_log_poly(T, x), [0.3, 0.04, 0.4], rtol=1e-6)


def test_not_a_gaussian():
    assert np.isnan(gaus_fit_log_poly(T, np.zeros(T.size))).all()
    assert np.isnan(gaus_fit_log_poly(T, np.ones(T.size))).all()  # flat: no curvature
    assert np.isnan(gaus_fit_log_poly(T, 1 + (T - 0.3) ** 2)).all()  # convex
    spike = np.zeros(T.size)
    spike[100] = 1.0
    assert np.isnan(gaus_fit_log_poly(T, spike)).all()  # fewer than three samples above the threshold
    assert np.isnan(gaus_fit_log_poly(T[:2], [1.0, 2.0])).all()
    with_nan = gaus_val(T, [1.0, 0.05, 0.3])
    with_nan[5] = np.nan
    assert np.isnan(gaus_fit_log_poly(T, with_nan)).all()


def test_starting_point_of_gaus_fit():
    g = np.random.default_rng(1)
    p = np.array([0.3, 0.04, 0.25])
    x = gaus_val(T, p) + 0.01 * g.standard_normal(T.size)
    p0 = gaus_fit_log_poly(T, x)
    refined = gaus_fit(T, x, p0)
    assert np.allclose(p0, p, rtol=0.05) and np.allclose(refined, p, rtol=0.03)
    assert np.sum((gaus_val(T, refined) - x) ** 2) <= np.sum((gaus_val(T, p0) - x) ** 2)


def test_orientation():
    x = gaus_val(T, [0.3, 0.04, 0.2])
    a = gaus_fit_log_poly(T, x)
    assert np.array_equal(a, gaus_fit_log_poly(T.reshape(-1, 1), x.reshape(1, -1)))
    assert np.array_equal(a, gaus_fit_log_poly(list(T), list(x)))


def test_bad_input():
    x = gaus_val(T, [0.3, 0.04, 0.2])
    for args in ((T[:-1], x), (T, x, -0.1), (T, x, 1.0), (T, x, 0.2, 0), (T, x, 0.2, 1.5)):
        with pytest.raises(ValueError):
            gaus_fit_log_poly(*args)
