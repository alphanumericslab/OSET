"""Unit tests of state_space_identify_em: the likelihood never decreases and ends above that of the true
parameters, the mixing matrix and the noise covariance are recovered, the returned states are the Kalman smoother
of the returned parameters, the estimation of Q, the stopping rule, a single channel, warnings and input
validation. Mirrored by matlab/tests/unit/test_state_space_identify_em.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.generic.filters import state_space_filter_ekf
from oset.generic.modeling import state_space_identify_em

pytestmark = pytest.mark.unit

A = np.diag([0.95, 0.3])
H = np.array([[1.0, 0.5], [0.3, 1.0], [-0.7, 0.8], [0.5, -0.6]])


def _simulate(n, noise_sd, seed):
    g = np.random.default_rng(seed)
    s = np.zeros((2, n))
    for k in range(1, n):
        s[:, k] = A @ s[:, k - 1] + g.standard_normal(2)
    x = H @ s + noise_sd * g.standard_normal((4, n))
    return s, x, H + 0.3 * g.standard_normal(H.shape)


def test_likelihood_increases_and_parameters_are_recovered():
    s, x, H0 = _simulate(800, 0.7, 4)
    Hh, Q, R, sh, ll = state_space_identify_em(x, A, H0, np.eye(2), np.eye(4), 100)
    assert Hh.shape == (4, 2) and R.shape == (4, 4) and sh.shape == (2, 800) and ll.shape == (101,)
    assert np.array_equal(Q, np.eye(2))  # not estimated
    assert np.all(np.diff(ll) > -1e-6 * abs(ll[0]))  # EM never decreases the likelihood
    # the maximum of the likelihood is at least the likelihood of the true parameters
    ll_true = state_space_identify_em(x, A, H, np.eye(2), 0.49 * np.eye(4), 1)[4][0]
    assert ll[-1] > ll_true > ll[0]
    assert np.linalg.norm(Hh - H) < 0.3 * np.linalg.norm(H0 - H)
    assert np.allclose(np.diag(R), 0.49, atol=0.2) and np.allclose(R, R.T)
    # the smoothed states follow the true ones
    assert np.corrcoef(sh[0], s[0])[0, 1] > 0.95


def test_states_are_the_smoother_of_the_returned_parameters():
    _, x, H0 = _simulate(300, 0.7, 5)
    for n_iter, tol in ((3, 0.0), (100, 1e-4)):
        Hh, Q, R, sh, ll = state_space_identify_em(x, A, H0, np.eye(2), np.eye(4), n_iter, False, tol, [0.5, -0.5], 2.0)
        ref = state_space_filter_ekf(x, A, Hh, None, None, [0.5, -0.5], 2.0, Q, R)[1]
        assert np.allclose(sh, ref, atol=1e-8)
    assert ll.size < 101  # stopped by the tolerance


def test_estimate_q():
    _, x, _ = _simulate(800, 0.7, 4)
    Hh, Q, R, _, ll = state_space_identify_em(x, A, H, 4 * np.eye(2), 0.49 * np.eye(4), 30, True)
    assert np.all(np.diff(ll) > -1e-6 * abs(ll[0]))
    assert np.count_nonzero(Q - np.diag(np.diag(Q))) == 0 and np.all(np.diag(Q) > 0)
    # the product H Q H' (the observable part) moves toward the truth H I H'
    start = np.linalg.norm(H @ (4 * np.eye(2)) @ H.T - H @ H.T)
    assert np.linalg.norm(Hh @ Q @ Hh.T - H @ H.T) < 0.5 * start


def test_single_channel_and_orientation():
    g = np.random.default_rng(6)
    s = np.zeros(800)
    for k in range(1, 800):
        s[k] = 0.9 * s[k - 1] + g.standard_normal()
    x = 2.0 * s + 0.5 * g.standard_normal(800)
    out = [state_space_identify_em(v, 0.9, 1.0, 1.0, 1.0, 40) for v in (x, x.reshape(1, -1), x.reshape(-1, 1))]
    for Hh, Q, R, sh, ll in out:
        assert Hh.shape == (1, 1) and R.shape == (1, 1) and sh.shape == (1, 800)
        # from H0 = 1 toward the true gain 2 (H and R trade off slowly in one channel)
        assert 1.5 < Hh[0, 0] < 2.3 and 0.1 < R[0, 0] < 1.0 and np.all(np.diff(ll) > 0)
        assert np.array_equal(Hh, out[0][0])


def test_warnings_and_bad_input():
    _, x, H0 = _simulate(50, 0.7, 7)
    with pytest.warns(UserWarning, match="Q0 .process noise. is zero"):
        state_space_identify_em(x, A, H0, np.zeros((2, 2)), np.eye(4), 1, P0=1.0)
    x_nan = x.copy()
    x_nan[0, 3] = np.nan
    bad = [
        (x, np.ones((2, 3)), H0, np.eye(2), np.eye(4)),
        (x, A, H0[:3], np.eye(2), np.eye(4)),
        (x, A, H0, np.eye(3), np.eye(4)),
        (x, A, H0, np.eye(2), np.eye(3)),
        (x_nan, A, H0, np.eye(2), np.eye(4)),
        (x[:, :1], A, H0, np.eye(2), np.eye(4)),
        (x, A, H0, np.eye(2), np.eye(4), 0),
        (x, A, H0, np.eye(2), np.eye(4), 2.5),
        (x, A, H0, np.eye(2), np.eye(4), 5, False, 1e-7, [0.0, 0.0, 0.0]),
        (x, A, H0, np.eye(2), np.eye(4), 5, False, 1e-7, None, np.eye(3)),
    ]
    for args in bad:
        with pytest.raises(ValueError):
            state_space_identify_em(*args)
