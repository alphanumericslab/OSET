"""Unit tests of linear_dynamics_identify_ls: the transition matrix and the modes of a known system are recovered
(free response: exactly; noise-driven: with the noise covariance), a change of dynamics is followed, the order of
the eigenvalues, a single channel, and input validation. Mirrored by
matlab/tests/unit/test_linear_dynamics_identify_ls.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.generic.modeling import linear_dynamics_identify_ls

pytestmark = pytest.mark.unit


def _rotation(r, a):
    return r * np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


def _free_response(A, n):
    x = np.zeros((A.shape[0], n))
    x[:, 0] = 1
    for k in range(n - 1):
        x[:, k + 1] = A @ x[:, k]
    return x


def test_free_response_is_exact():
    r, a = 0.99, 0.2
    A0 = _rotation(r, a)
    A, lam, Q, last = linear_dynamics_identify_ls(_free_response(A0, 300), 20, 5)
    assert A.shape == (2, 2, 56) and lam.shape == (2, 56) and Q.shape == A.shape
    assert np.array_equal(last, np.arange(20, 300, 5))
    assert np.allclose(A, A0[:, :, None], atol=1e-10) and np.allclose(np.abs(lam), r)
    # conjugate pair: the positive angle first
    assert np.allclose(np.angle(lam[0]), a) and np.allclose(np.angle(lam[1]), -a)
    assert np.max(np.abs(Q)) < 1e-20


def test_change_of_dynamics():
    x = np.hstack([_free_response(_rotation(0.999, 0.1), 400), 5 * _free_response(_rotation(0.999, 0.4), 400)])
    A, lam, _Q, last = linear_dynamics_identify_ls(x, 30)
    angle = np.angle(lam[0])
    assert np.allclose(angle[last < 400], 0.1) and np.allclose(angle[last >= 432], 0.4)


def test_noise_driven_system():
    g = np.random.default_rng(1)
    A0 = np.array([[0.9, 0.2, 0.0], [0.0, 0.5, 0.1], [0.0, 0.0, -0.7]])
    L = np.array([[1.0, 0, 0], [0.5, 1, 0], [0, 0.3, 2]])
    x = np.zeros((3, 20001))
    for k in range(20000):
        x[:, k + 1] = A0 @ x[:, k] + L @ g.standard_normal(3)
    A, lam, Q, last = linear_dynamics_identify_ls(x, 20000)
    assert A.shape == (3, 3, 1) and last.tolist() == [20000]
    assert np.allclose(A[:, :, 0], A0, atol=0.03) and np.allclose(Q[:, :, 0], L @ L.T, atol=0.15)
    # real eigenvalues by decreasing magnitude
    assert np.allclose(lam[:, 0], [0.9, -0.7, 0.5], atol=0.03)


def test_single_channel_and_orientation():
    x = 0.8 ** np.arange(50)
    for v in (x, x.reshape(1, -1), x.reshape(-1, 1)):
        A, lam, Q, last = linear_dynamics_identify_ls(v, 10, 10)
        assert A.shape == (1, 1, 4) and np.allclose(A, 0.8) and np.allclose(lam, 0.8)


def test_bad_input():
    x = np.random.default_rng(0).standard_normal((2, 50))
    for args in ((x, 2), (x, 50), (x, 10.5), (x, 10, 0), (x, 10, 1.5)):
        with pytest.raises(ValueError):
            linear_dynamics_identify_ls(*args)
