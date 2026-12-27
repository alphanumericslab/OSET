"""Unit tests of state_space_filter_ekf: the linear filter is the recursive mean of a constant and the smoother the
batch least-squares solution of a random walk; a nonlinear frequency tracker with a gap; missing channels; inputs;
adaptation of R; state bounds; matrices and functions give the same results; orientation and input validation.
Mirrored by matlab/tests/unit/test_state_space_filter_ekf.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
import pytest

from oset.generic.filters import state_space_filter_ekf

pytestmark = pytest.mark.unit

F = np.array([[1.0, 1.0], [0.0, 1.0]])


def _tracker():
    """Sinusoid of slowly varying frequency in noise, with a gap; the states are the phase and its step."""
    g = np.random.default_rng(3)
    n = 2000
    step = 0.1 + 0.02 * np.sin(np.arange(n) / 300)
    y = np.cos(np.cumsum(step)) + 0.2 * g.standard_normal(n)
    y[1000:1010] = np.nan
    model = {"f": lambda X, u, k: F @ X, "h": lambda X, u, k: np.cos(X[:1]),
             "jac_f": lambda X, u, k: (F, np.eye(2)),
             "jac_h": lambda X, u, k: (np.array([[-np.sin(X[0]), 0.0]]), np.eye(1)),
             "X0": [0.0, 0.11], "P0": np.diag([0.1, 1e-3]), "Q": np.diag([1e-6, 1e-7]), "R": 0.04}
    return y, step, model


def test_constant_state_is_the_recursive_mean():
    y = np.array([2.0, 4.0, 3.0, 7.0, -1.0, 5.0])
    with pytest.warns(UserWarning, match="Q .process noise. is zero"):
        Xhat, Xsmooth, Phat, Psmooth, innov = state_space_filter_ekf(y, 1.0, 1.0, None, None, 0.0, 1e12, 0.0, 2.0)
    n = np.arange(1, 7)
    assert Xhat.shape == (1, 6) and Phat.shape == (1, 1, 6) and innov.shape == (1, 6)
    assert np.allclose(Xhat[0], np.cumsum(y) / n, rtol=1e-9) and np.allclose(Phat[0, 0], 2.0 / n, rtol=1e-9)
    # without process noise the smoother gives the final estimate at every sample
    assert np.allclose(Xsmooth[0], y.mean(), rtol=1e-9) and np.allclose(Psmooth[0, 0], 2.0 / 6, rtol=1e-9)
    assert innov[0, 0] == 2.0


def test_smoother_is_the_batch_least_squares_solution():
    g = np.random.default_rng(0)
    n, q, r, x0, p0 = 60, 0.3, 0.5, 1.0, 4.0
    y = np.cumsum(g.standard_normal(n)) + g.standard_normal(n)
    y[[7, 8, 30]] = np.nan
    _, Xsmooth, _, Psmooth, innov = state_space_filter_ekf(y, 1.0, 1.0, None, None, x0, p0, q, r)
    # normal equations of sum (y - x)^2 / r + sum (x[k+1] - x[k])^2 / q + (x[0] - x0)^2 / p0
    obs = np.isfinite(y)
    Dm = np.diff(np.eye(n), axis=0)
    J = np.diag(obs / r) + Dm.T @ Dm / q
    J[0, 0] += 1 / p0
    b = np.where(obs, y, 0.0) / r
    b[0] += x0 / p0
    assert np.allclose(Xsmooth[0], np.linalg.solve(J, b), atol=1e-9)
    assert np.allclose(Psmooth[0, 0], np.diag(np.linalg.inv(J)), atol=1e-9)
    assert np.array_equal(np.isnan(innov[0]), ~obs)


def test_nonlinear_frequency_tracking_with_a_gap():
    y, step, model = _tracker()
    Xhat, Xsmooth, Phat, Psmooth, innov = state_space_filter_ekf(y, **model)
    mid = slice(200, -200)
    err_f = np.sqrt(np.mean((Xhat[1, mid] - step[mid]) ** 2))
    err_s = np.sqrt(np.mean((Xsmooth[1, mid] - step[mid]) ** 2))
    assert err_s < err_f < 0.01  # the phase step is 0.08 to 0.12 rad per sample
    assert np.isnan(innov[0, 1000:1010]).all() and np.isfinite(innov[0, :1000]).all()
    assert np.isfinite(Xsmooth).all()
    assert np.all(Psmooth[1, 1] <= Phat[1, 1] + 1e-12)  # all the samples never know less than the past ones
    # the covariance grows over the gap, where the state is only predicted
    assert Phat[0, 0, 1009] > Phat[0, 0, 999]


def test_r_adaptation():
    y, step, model = _tracker()
    model["R"] = 0.4  # ten times the noise variance
    fixed = state_space_filter_ekf(y, **model)[0]
    adapted = state_space_filter_ekf(y, **model, gamma=0.95, r_adapt_wlen=21)[0]
    late = slice(400, 1800)

    def rmse(v):
        return np.sqrt(np.mean((v[1, late] - step[late]) ** 2))

    assert rmse(adapted) < rmse(fixed) and rmse(adapted) < 0.01
    # a scalar R of two channels becomes a matrix when adapted
    g = np.random.default_rng(7)
    truth = np.cumsum(0.1 * g.standard_normal(500))
    y2 = truth + np.array([[0.3], [0.6]]) * g.standard_normal((2, 500))
    Xhat, _, _, _, innov = state_space_filter_ekf(y2, 1.0, np.ones((2, 1)), None, None, 0.0, 1.0, 0.01, 1.0,
                                                  gamma=0.9, r_adapt_wlen=20)
    assert np.sqrt(np.mean((Xhat[0, 100:] - truth[100:]) ** 2)) < 0.25


def test_r_adaptation_with_a_changing_noise_gain():
    # the state is not observed by the first two samples; the same noise (1, 1) with the first gain 1 or 10
    for gain in (1.0, 10.0):
        Xhat = state_space_filter_ekf([gain, 1.0, 1.0], 1.0, lambda X, u, k: (k == 2) * X, None,
                                      lambda X, u, k: ((k == 2) * 1.0, gain if k == 0 else 1.0),
                                      0.0, 0.5, 0.25, 1.0, gamma=0.5, r_adapt_wlen=2)[0]
        # third sample: prior variance 1 and adapted R = 1
        assert Xhat[0, 2] == pytest.approx(0.5, abs=1e-12)
    # two sensors of changing gains, with an incomplete sample: the filter of the observations divided by the gains
    g = np.random.default_rng(8)
    n = 200
    gains = np.vstack([1 + 0.9 * np.sin(np.arange(n) / 9), np.exp(np.cos(np.arange(n) / 17))])
    z = np.cumsum(0.1 * g.standard_normal(n)) / gains + np.array([[0.3], [0.6]]) * g.standard_normal((2, n))
    z[1, 50] = np.nan
    args = (None, 0.0, 1.0, 0.01, np.eye(2))
    a = state_space_filter_ekf(gains * z, 1.0, lambda X, u, k: np.ones(2) * X, args[0],
                               lambda X, u, k: (np.ones((2, 1)), np.diag(gains[:, k])), *args[1:],
                               gamma=0.9, r_adapt_wlen=20)
    b = state_space_filter_ekf(z, 1.0, lambda X, u, k: X / gains[:, k], args[0],
                               lambda X, u, k: (1 / gains[:, k:k + 1], np.eye(2)), *args[1:],
                               gamma=0.9, r_adapt_wlen=20)
    for va, vb in zip(a[:4], b[:4]):
        assert np.allclose(va, vb, rtol=0, atol=1e-10)
    assert np.allclose(a[4], gains * b[4], rtol=0, atol=1e-10, equal_nan=True)


def test_zero_q_corrects_the_initial_uncertainty():
    # prior 0 of variance 1, measurement 2 of variance 1: the estimate is their mean
    with pytest.warns(UserWarning, match="only correct the initial uncertainty P0"):
        Xhat, _, Phat, _, _ = state_space_filter_ekf([2.0, np.nan], 1.0, 1.0, None, None, 0.0, 1.0, 0.0, 1.0)
    assert np.allclose(Xhat, 1.0) and Phat[0, 0, 0] == pytest.approx(0.5)


def test_missing_channel_is_left_out():
    g = np.random.default_rng(1)
    truth = np.cumsum(0.1 * g.standard_normal(300))
    y = np.vstack([truth + 0.3 * g.standard_normal(300), truth + 0.3 * g.standard_normal(300)])
    C = np.array([[1.0], [1.0]])
    one = state_space_filter_ekf(y[0], 1.0, 1.0, None, None, 0.0, 10.0, 0.01, 0.09)
    y_nan = y.copy()
    y_nan[1] = np.nan
    two = state_space_filter_ekf(y_nan, 1.0, C, None, None, 0.0, 10.0, 0.01, 0.09)
    assert np.allclose(two[0], one[0]) and np.allclose(two[1], one[1]) and np.allclose(two[3], one[3])
    assert np.isnan(two[4][1]).all() and np.allclose(two[4][0], one[4][0])
    # two channels halve the variance of the estimate
    both = state_space_filter_ekf(y, 1.0, C, None, None, 0.0, 10.0, 0.01, 0.09)
    assert np.mean((both[1][0] - truth) ** 2) < np.mean((one[1][0] - truth) ** 2)


def test_matrices_and_functions_agree():
    g = np.random.default_rng(2)
    A = np.array([[0.9, 0.2], [-0.1, 0.8]])
    C = np.array([[1.0, 0.5], [0.0, 1.0], [1.0, -1.0]])
    y = g.standard_normal((3, 80))
    Q = np.array([[0.2, 0.05], [0.05, 0.1]])
    R = np.diag([0.5, 0.4, 0.3])
    a = state_space_filter_ekf(y, A, C, None, None, [0.0, 0.0], 2.0, Q, R, alpha=0.98)
    b = state_space_filter_ekf(y, lambda X, u, k: A @ X, lambda X, u, k: C @ X, lambda X, u, k: (A, np.eye(2)),
                               lambda X, u, k: (C, np.eye(3)), [0.0, 0.0], 2.0 * np.eye(2), Q, R, alpha=0.98)
    for va, vb in zip(a, b):
        assert np.allclose(va, vb, rtol=1e-12, atol=1e-12)
    # noise Jacobians: w = L w' with cov(w') = I gives the same filter as Q = L L'
    L = np.linalg.cholesky(Q)
    c = state_space_filter_ekf(y, lambda X, u, k: A @ X, C, lambda X, u, k: (A, L), None, [0.0, 0.0], 2.0, 1.0, R,
                               alpha=0.98)
    assert np.allclose(c[1], a[1], atol=1e-10)


def test_inputs_and_sample_index():
    u = np.arange(10.0)
    seen = []

    def f(X, u_k, k):
        seen.append(k)
        return X + u_k

    y = np.full(10, np.nan)  # prediction only
    Xhat, Xsmooth, _, _, innov = state_space_filter_ekf(y, f, 1.0, lambda X, u_k, k: (1.0, 1.0), None, 0.0, 1.0,
                                                        0.1, 1.0, u)
    assert np.allclose(Xhat[0], np.concatenate([[0], np.cumsum(u)[:-1]])) and np.isnan(innov).all()
    assert seen == list(range(10))
    assert np.allclose(Xsmooth, Xhat)
    assert np.allclose(state_space_filter_ekf(y, f, 1.0, lambda X, u_k, k: (1.0, 1.0), None, 0.0, 1.0, 0.1, 1.0,
                                              u.reshape(-1, 1))[0], Xhat)


def test_state_bounds_and_orientation():
    g = np.random.default_rng(5)
    y = 0.2 + 0.5 * g.standard_normal(200)
    free = state_space_filter_ekf(y, 1.0, 1.0, None, None, 0.2, 1.0, 0.01, 0.25)
    bounded = state_space_filter_ekf(y, 1.0, 1.0, None, None, 0.2, 1.0, 0.01, 0.25, state_bounds=[[0.0, np.inf]])
    assert free[0].min() < 0 and bounded[0].min() >= 0 and bounded[1].min() >= 0
    column = state_space_filter_ekf(y.reshape(-1, 1), 1.0, 1.0, None, None, 0.2, 1.0, 0.01, 0.25)
    assert all(np.array_equal(a, b) for a, b in zip(free, column))


def test_zero_r_warns_and_default_is_silent():
    y = np.arange(5.0)
    with pytest.warns(UserWarning, match="R .observation noise. is zero"):
        Xhat = state_space_filter_ekf(y, 1.0, 1.0, None, None, 0.0, 1.0, 1.0, 0.0)[0]
    assert np.allclose(Xhat[0], y)  # the measurements are taken as exact
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        state_space_filter_ekf(y, 1.0, 1.0, None, None, 0.0, 1.0, 1.0, 1.0)


def test_bad_input():
    y = np.zeros((2, 10))
    C = np.ones((2, 1))
    ok = (y, 1.0, C, None, None, 0.0, 1.0, 1.0, 1.0)
    state_space_filter_ekf(*ok)
    bad = [
        (y, 1.0, C, None, None, [], 1.0, 1.0, 1.0),  # no state
        (y, 1.0, C, None, None, 0.0, np.eye(2), 1.0, 1.0),  # P0 size
        (y, np.eye(2), C, None, None, 0.0, 1.0, 1.0, 1.0),  # f size
        (y, 1.0, np.ones((3, 1)), None, None, 0.0, 1.0, 1.0, 1.0),  # h size
        (y, lambda X, u, k: X, C, None, None, 0.0, 1.0, 1.0, 1.0),  # no jac_f
        (y, 1.0, lambda X, u, k: C @ X, None, None, 0.0, 1.0, 1.0, 1.0),  # no jac_h
        (y, 1.0, C, None, None, 0.0, 1.0, np.ones((2, 3)), 1.0),  # Q not square
        (y, 1.0, C, None, None, 0.0, 1.0, np.eye(2), 1.0),  # Q does not fit B
        (y, 1.0, C, None, None, 0.0, 1.0, 1.0, np.eye(3)),  # R does not fit D
        (y, 1.0, C, None, None, 0.0, 1.0, 1.0, 1.0, np.zeros(7)),  # u length
    ]
    for args in bad:
        with pytest.raises(ValueError):
            state_space_filter_ekf(*args)
    for kwargs in ({"alpha": 0.0}, {"alpha": 1.5}, {"gamma": 0.0}, {"gamma": 0.9}, {"gamma": 0.9, "r_adapt_wlen": 2.5},
                   {"state_bounds": [[1.0, 0.0]]}, {"state_bounds": [0.0, 1.0, 2.0]}):
        with pytest.raises(ValueError):
            state_space_filter_ekf(*ok, **kwargs)
