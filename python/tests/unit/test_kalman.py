"""Kalman filter based tools."""

import numpy as np
import pytest
from scipy.signal import lfilter

from oset.generic.filters import arma_filter_kalman
from oset.generic.modeling import tvar_identify_kalman, tvar_identify_kalman_adaptive

pytestmark = pytest.mark.unit


@pytest.fixture(scope="module")
def ar2():
    return lfilter([1], [1, -1.5, 0.7], np.random.default_rng(0).standard_normal(1500))


def test_arma_kalman_filter_denoises(ar2):
    noisy = ar2 + 0.5 * np.random.default_rng(1).standard_normal(ar2.size)
    out = arma_filter_kalman(noisy, [1], [1, -1.5, 0.7], 1, 0.25, None, 15)  # no sampling rate: 1% of the signal
    y_ks, P_ks, gain = out[2], out[5], out[6]
    assert np.std(y_ks - ar2) < 0.85 * np.std(noisy - ar2)
    assert P_ks.shape == (2, 2, ar2.size) and gain.shape == (2, ar2.size)
    with pytest.raises(ValueError):
        arma_filter_kalman(noisy, [1, 2, 3], [1, -0.5], None, None, None, 15)  # not strictly proper
    with pytest.raises(ValueError):
        arma_filter_kalman(noisy, [1], [1, -0.5], 1, 1, 1, 10, "bogus")


def test_arma_kalman_filter_r_adaptation():
    # matlab_issues item 95: with gamma != 1, r is adapted recursively (r[n+1] = gamma*r[n] + ...)
    # and tracks a step of the observation noise variance (0.25 -> 4); legacy=True keeps the
    # previous adaptation, which blends the given r and stays near it
    import warnings

    s = lfilter([1], [1, -1.5, 0.7], np.random.default_rng(3).standard_normal(6000))
    rt = np.r_[np.full(3000, 0.25), np.full(3000, 4.0)]
    y = s + np.sqrt(rt) * np.random.default_rng(4).standard_normal(6000)
    a = [1, -1.5, 0.7]
    r_new = arma_filter_kalman(y, [1], a, 1, 0.25, 0.99, 100)[10]
    r_old = arma_filter_kalman(y, [1], a, 1, 0.25, 0.99, 100, None, None, None, None, True)[10]
    assert np.mean(r_new[2000:3000]) == pytest.approx(0.25, rel=0.3)
    assert np.mean(r_new[5000:]) == pytest.approx(4, rel=0.3)
    assert np.mean(r_old[5000:]) < 0.5  # legacy: near the given r (0.25), far from 4
    o = arma_filter_kalman(y, [1], a, 1, 0.25, 1, 100)
    n = arma_filter_kalman(y, [1], a, 1, 0.25, 1, 100, legacy=True)
    assert all(np.array_equal(u, v) for u, v in zip(o, n))
    rv = np.full(6000, 0.25)
    rv[99:110] = np.inf  # inf: missing samples, kept
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r3 = arma_filter_kalman(y, [1], a, 1, rv, 0.99, 100)[10]
    assert np.all(np.isinf(r3[99:110])) and np.all(np.isfinite(np.delete(r3, range(99, 110))))
    # a vector r keeps the per-sample blend of the code before 2026 (identical to legacy=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v = arma_filter_kalman(y, [1], a, 1, rv, 0.99, 100)
        vl = arma_filter_kalman(y, [1], a, 1, rv, 0.99, 100, legacy=True)
    assert all(np.array_equal(u, w) for u, w in zip(v, vl))
    with pytest.raises(ValueError):
        arma_filter_kalman(y, [1], a, 1, 0.25, 0.99, 100, legacy=[1, 1])


def test_arma_kalman_filter_long_innovation_window(ar2):
    # matlab_issues item 188: an innov_wlen longer than y is capped at len(y) (MATLAB stopped with
    # an index error): same outputs as innov_wlen = len(y)
    y = ar2[:20]
    o = arma_filter_kalman(y, [1], [1, -1.5, 0.7], 1, 0.25, 0.9, 50)
    c = arma_filter_kalman(y, [1], [1, -1.5, 0.7], 1, 0.25, 0.9, 20)
    assert all(np.array_equal(u, v) for u, v in zip(o, c))
    assert np.all(np.isfinite(o[7]))


def test_ar_coefficient_tracking(ar2):
    kf, ks = tvar_identify_kalman(ar2, 2, [0, 0], 1e-5, 1.0, 1.0, 1.0)
    np.testing.assert_allclose(ks[:, -500:].mean(axis=1), [-1.5, 0.7], atol=0.1)
    assert kf.shape == ks.shape == (2, ar2.size)
    a_ks = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, None, 150)[2]  # no sampling rate: 1/10 of the signal
    np.testing.assert_allclose(a_ks[:, -500:].mean(axis=1), [-1.5, 0.7], atol=0.1)


def test_tvar_identify_kalman_offset_invariance():
    """matlab_issues item 106: the AR model is fitted to the zero-mean signal, so a constant
    offset of the data leaves the coefficients unchanged."""
    y = lfilter([1], [1, -1.5, 0.7], np.random.default_rng(2).standard_normal(2000))
    kf, ks = tvar_identify_kalman(y, 2, [0, 0], 1e-5, 1.0, 1.0, 1.0)
    kf5, ks5 = tvar_identify_kalman(y + 5, 2, [0, 0], 1e-5, 1.0, 1.0, 1.0)
    np.testing.assert_allclose(kf5, kf, rtol=0, atol=1e-10)
    np.testing.assert_allclose(ks5, ks, rtol=0, atol=1e-10)


def test_tvar_identify_kalman_recovers_known_ar2():
    """A long stationary AR(2) record (with an offset) and a small process noise: the smoothed
    coefficients settle on the true [-1.5, 0.7]."""
    y = 3 + lfilter([1], [1, -1.5, 0.7], np.random.default_rng(3).standard_normal(10000))
    kf, ks = tvar_identify_kalman(y, 2, [0, 0], 1e-7, 1.0, 1.0, 1.0)
    np.testing.assert_allclose(ks[:, -5000:].mean(axis=1), [-1.5, 0.7], atol=0.03)
    np.testing.assert_allclose(kf[:, -1], [-1.5, 0.7], atol=0.05)


def test_tvar_identify_kalman_adaptive_q_zero_learns_constant_ar(ar2):
    """matlab_issues item 110: the default P0 no longer scales with Q, so Q = 0 gives recursive
    least squares (it used to keep every coefficient at 0, with a singular smoother). A
    user-given Q = 0 warns (2026-12-21), on purpose here."""
    with pytest.warns(UserWarning, match="tvar_identify_kalman_adaptive: Q"):
        a_post, a_ks = tvar_identify_kalman_adaptive(ar2, 2, 0, 1.0, None, 150)[1:3]
    np.testing.assert_allclose(a_post[:, -1], [-1.5, 0.7], atol=0.05)
    np.testing.assert_allclose(a_ks, np.repeat(a_post[:, -1:], ar2.size, axis=1), atol=1e-8)


def test_tvar_identify_kalman_adaptive_requires_q_checks_x0_p0(ar2):
    with pytest.raises(ValueError, match="Q"):
        tvar_identify_kalman_adaptive(ar2, 2, None, 1.0, None, 150)
    with pytest.raises(ValueError, match="X0"):
        tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, None, 150, X0=[0, 0, 0])
    with pytest.raises(ValueError, match="P0"):
        tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, None, 150, P0=np.eye(3))


def test_tvar_identify_kalman_adaptive_legacy_initial_values(ar2):
    """X0 = 0 and P0 = 1e8 * Q reproduce the output before matlab_issues item 110."""
    a_ks = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, 0.95, 150, X0=[0, 0], P0=1e8 * 1e-5)[2]
    legacy = [[-1.5195715805178698, -1.508060457358743, -1.4715167309750958],
              [0.6803465643978693, 0.683532740096948, 0.7310229929587447]]
    np.testing.assert_allclose(a_ks[:, [0, 99, -1]], legacy, rtol=1e-12, atol=0)


def test_tvar_kalman_sys_identify_arguments_and_missing_samples(ar2):
    """7- and 8-argument calls, a matrix Q, and NaN samples skipped without corrupting the run."""
    out7 = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, 0.95, 25, None)
    out8 = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, 0.95, 25, None, 4)
    assert out7[8].shape == out8[8].shape == (2, len(ar2))
    a_q = tvar_identify_kalman_adaptive(ar2, 2, np.diag([1e-5, 1e-5]), 1.0, None, 150)[2]
    np.testing.assert_allclose(a_q, tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1.0, None, 150)[2])
    y = ar2.copy()
    y[[100, 500, 501, 502]] = np.nan
    out = tvar_identify_kalman_adaptive(y, 2, 1e-5, 1.0, None, 150)
    a_nan, innov = out[2], out[10]
    assert np.all(np.isfinite(a_nan)) and np.isnan(innov[100]) and np.isnan(innov[503])
    np.testing.assert_allclose(a_nan[:, -500:].mean(axis=1), [-1.5, 0.7], atol=0.1)
