"""Unit tests of sobi (the OSET entry point of the SOBI implementation kept in oset/_third_party/sobi): separation
of autoregressive sources, Gaussian sources that a single lag (amuse) cannot separate, the order and signs of the
components, exactly diagonal lagged covariances for two channels, and input validation. Mirrored by
matlab/tests/unit/test_sobi.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""


import numpy as np
import pytest
from scipy.signal import lfilter

import oset._third_party.sobi.sobi as third_party
from oset.bss import amuse, sobi
from oset.bss.periodic import sobi as sobi_periodic

pytestmark = pytest.mark.unit


def _isr_db(G):
    """Worst interference-to-signal ratio of a global matrix W A, over the outputs (dB)."""
    G2 = np.sort(G ** 2, axis=1)
    return 10 * np.log10(np.max(G2[:, :-1].sum(axis=1) / G2[:, -1]))


def _ar_sources(coefs, n=20000, seed=0):
    g = np.random.default_rng(seed)
    s = np.array([lfilter([1], [1, -a], g.standard_normal(n)) for a in coefs])
    return s, g.standard_normal((len(coefs), len(coefs)))


def test_separates_ar_sources():
    s, A0 = _ar_sources((0.95, 0.5, -0.6))
    y, W, A = sobi(A0 @ s + 10)  # the channel means are removed
    assert sobi is sobi_periodic and y.shape == s.shape and W.shape == A.shape == (3, 3)
    assert _isr_db(W @ A0) < -20
    assert np.allclose(np.cov(y), np.eye(3), atol=1e-2) and np.allclose(A @ W, np.eye(3))
    assert np.allclose(y, W @ (A0 @ s - (A0 @ s).mean(axis=1, keepdims=True)))
    # slowest component first: the sources in the order of their AR coefficients 0.95, 0.5, -0.6
    assert np.argmax(np.abs(W @ A0), axis=1).tolist() == [0, 1, 2]
    lag1 = [np.mean(c[1:] * c[:-1]) for c in y]
    assert lag1[0] > lag1[1] > lag1[2]
    # deterministic signs: the entry of largest magnitude of each row of W is positive
    assert np.all(W[np.arange(3), np.argmax(np.abs(W), axis=1)] > 0)


def test_several_lags_separate_what_one_lag_cannot():
    # two Gaussian sources with the same autocorrelation at lag 1 (0.5) and different ones at lag 2:
    # an AR(1) process (0.25 at lag 2) and an MA(1) process (0 at lag 2)
    g = np.random.default_rng(3)
    e = g.standard_normal((2, 100001))
    s = np.vstack([lfilter([1], [1, -0.5], e[0])[1:], e[1, 1:] + e[1, :-1]])
    A0 = np.array([[1.0, 0.6], [-0.4, 1.0]])
    x = A0 @ s
    isr_sobi, isr_amuse = _isr_db(sobi(x, 5)[1] @ A0), _isr_db(amuse(x, 1)[1] @ A0)
    assert isr_sobi < -20 and isr_sobi < isr_amuse - 10  # a single lag cannot tell them apart
    # with n_lags = 1, sobi is amuse at lag 1 (same components up to their sign), when the lag-1 values differ
    s2, B0 = _ar_sources((0.9, -0.3), 5000, 1)
    x2 = B0 @ s2
    x2 = x2 - x2.mean(axis=1, keepdims=True)
    c = np.corrcoef(np.vstack([sobi(x2, 1)[0], amuse(x2, 1)[0]]))[:2, 2:]
    assert np.allclose(np.abs(c), np.eye(2), atol=1e-6)


def test_two_channels_are_exactly_diagonalized_at_one_lag():
    s, A0 = _ar_sources((0.9, -0.3), 5000, 1)
    y = sobi(A0 @ s, 1)[0]
    c = y[:, 1:] @ y[:, :-1].T / (y.shape[1] - 1)
    assert abs(c[0, 1] + c[1, 0]) < 1e-9  # the symmetrized lagged covariance is diagonal


def test_iteration_controls():
    s, A0 = _ar_sources((0.95, 0.5, -0.6), 5000)
    x = A0 @ s
    full = sobi(x)[1]
    assert not np.allclose(sobi(x, max_sweeps=1)[1], full, atol=1e-6)  # one sweep is not converged
    assert np.allclose(sobi(x, 10, 100, 1e-12)[1], full, atol=1e-6)
    z = np.random.default_rng(0).standard_normal((2, 4, 4))
    z = z + z.transpose(0, 2, 1)
    v, sweeps = third_party._joint_diagonalization(z.copy(), 50, 1e-10)
    assert np.allclose(v.T @ v, np.eye(4)) and 1 < sweeps < 50


def test_bad_input():
    s, A0 = _ar_sources((0.9, -0.3), 200)
    x = A0 @ s
    for args in ((x, 0), (x, 200), (x, 2.5), (x, 5, 0), (np.vstack([x, x[0] + x[1]]),), (x[:, :1],)):
        with pytest.raises(ValueError):
            sobi(*args)
