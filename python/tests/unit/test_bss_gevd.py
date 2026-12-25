"""Unit tests of the shared generalized eigenvalue decomposition gevd_spd and of its users
(matlab_issues item 132): pica mode 2 with an indefinite lagged covariance, the legacy option of
pica, nsca and sca_*, the aliases with the long names, and amuse. Same tests in
matlab/tests/unit/test_bss_gevd.m.
"""

import numpy as np
import pytest
from scipy.linalg import eigh

from oset.bss import (
    amuse,
    nonstationary_component_analysis,
    nsca,
    periodic_component_analysis,
    pica,
    sca_bp,
    sca_dft,
    sca_ma,
    spectral_component_analysis_bp,
    spectral_component_analysis_dft,
    spectral_component_analysis_ma,
)
from oset.ecg.phase.synchronous_phase_samples import synchronous_phase_samples
from oset.generic.linear_algebra._gevd import gevd_spd

pytestmark = pytest.mark.unit


def _mixture():
    """4-channel mixture of two pulse trains and two chirps (as make_inputs.m of the parity inputs)."""
    n = 4000
    p1, p2 = np.zeros(n), np.zeros(n)
    p1[49::200], p2[29::137] = 1, 1
    t = np.arange(n)
    s = np.vstack([np.convolve(p1, np.hanning(33)[1:-1], "same"),  # MATLAB hanning(31), (21)
                   np.convolve(p2, np.hanning(23)[1:-1], "same"),
                   np.sin(0.37 * t ** 1.1), np.cos(0.11 * t ** 1.2)])
    M = np.array([[1, 0.5, -0.3, 0.2], [0.4, 1, 0.6, -0.5], [-0.2, 0.3, 1, 0.7], [0.6, -0.4, 0.2, 1]])
    return M @ s, p1, p2


def _same(a, b):
    for u, v in zip(a, b, strict=True):
        np.testing.assert_array_equal(u, v)


def test_gevd_spd_positive_definite_is_unchanged():
    x = np.random.default_rng(4).standard_normal((4, 500))
    M1 = x[:, 1:] @ x[:, :-1].T
    M1 = (M1 + M1.T) / 2
    M2 = x @ x.T
    W, lam, reg = gevd_spd(M1, M2)
    d, V = eigh(M1, M2)
    order = np.argsort(-d, kind="stable")
    assert not reg
    np.testing.assert_array_equal(W, V[:, order].T)  # bitwise: the matrix is not touched
    np.testing.assert_array_equal(lam, d[order])
    Ws = gevd_spd(M1, M2, True)[0]
    assert np.all(Ws[np.arange(4), np.argmax(np.abs(Ws), axis=1)] > 0)


def test_gevd_spd_floor_and_errors():
    M1, M2 = np.diag([1.0, 2, 3]), np.diag([1, -0.5, 1e-12])
    W, lam, reg = gevd_spd(M1, M2)
    assert reg
    assert np.all(np.diff(lam) <= 0)
    floor_ = np.sqrt(np.finfo(float).eps)  # default relative floor times the largest eigenvalue
    np.testing.assert_allclose(lam, np.sort([1, 2 / floor_, 3 / floor_])[::-1], rtol=1e-12)
    np.testing.assert_allclose(W @ np.diag([1, floor_, floor_]) @ W.T, np.eye(3), atol=1e-9)
    assert gevd_spd(M1, M2, False, 1e-15)[2]
    with pytest.raises(ValueError):
        gevd_spd(M1, M2, False, 2)
    with pytest.raises(ValueError):
        gevd_spd(M1, -np.eye(3))


def test_pica_mode_2_default():
    # the default mode 2: real eigenvalues in descending order, real unit-variance components
    x, p1, p2 = _mixture()
    y, W, A = pica(x, p1, p2, 2)
    # matrices averaged over the reference samples of each rhythm (matlab_issues item 212)
    T0, T1 = synchronous_phase_samples(p1)
    A1, B = x[:, T0] @ x[:, T1].T, x[:, T0] @ x[:, T0].T
    A1, B = (A1 + A1.T) / 2 / len(T0), (B + B.T) / 2 / len(T0)
    T0, T1 = synchronous_phase_samples(p2)
    A2 = x[:, T0] @ x[:, T1].T
    Wg, lam, reg = gevd_spd(A1, (A2 + A2.T) / 2 / len(T0), True)
    assert reg  # the lagged covariance of peaks2 is indefinite
    assert np.isrealobj(lam) and np.all(np.diff(lam) <= 0)
    assert np.isrealobj(y) and np.isrealobj(W) and np.all(np.isfinite(y))
    np.testing.assert_allclose(np.sum((W @ B) * W, axis=1), np.ones(4), rtol=1e-10)  # unit variance
    np.testing.assert_allclose(W, Wg / np.sqrt(np.sum((Wg @ B) * Wg, axis=1))[:, None], rtol=1e-12)
    np.testing.assert_array_equal(y, W @ x)
    np.testing.assert_allclose(W @ A, np.eye(4), atol=1e-8)


def test_legacy_modes_identical_on_full_rank_data():
    # legacy=True reproduces the default results whenever the second matrix is positive definite;
    # pica mode 0 up to the scale sqrt(NN1) of the sums (matlab_issues item 212)
    x, p1, p2 = _mixture()
    nn1 = len(synchronous_phase_samples(p1)[0])
    for new, old in ((pica(x, p1), pica(x, p1, legacy=True)),
                     (pica(x, p1, p2, 0), pica(x, p1, p2, 0, True))):
        np.testing.assert_allclose(new[1], old[1] * np.sqrt(nn1), rtol=1e-9, atol=1e-12)
        np.testing.assert_allclose(new[0], old[0] * np.sqrt(nn1), rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(new[2], old[2] / np.sqrt(nn1), rtol=1e-9, atol=1e-12)
    _same(nsca(x, np.arange(1000, 2000), np.arange(4000)),
          nsca(x, np.arange(1000, 2000), np.arange(4000), legacy=True))
    _same(sca_dft(x, 0.01, 0.05), sca_dft(x, 0.01, 0.05, legacy=True))
    _same(sca_bp(x, 0.01, 0.05), sca_bp(x, 0.01, 0.05, legacy=True))
    _same(sca_ma(x, 0.03, 0.02, 2), sca_ma(x, 0.03, 0.02, 2, legacy=True))
    with pytest.raises(ValueError):
        pica(x, p1, p2, 3)
    with pytest.raises(ValueError):
        pica(x, p1, None, 2)


def test_aliases_equal_main_functions():
    x, p1, p2 = _mixture()
    _same(periodic_component_analysis(x, p1, p2, 2), pica(x, p1, p2, 2))
    _same(periodic_component_analysis(x, p1, p2, 2, True), pica(x, p1, p2, 2, legacy=True))
    I, J = np.arange(1000, 2000), np.arange(4000)
    _same(nonstationary_component_analysis(x, I, J, "CORR"), nsca(x, I, J, "CORR"))
    _same(spectral_component_analysis_dft(x, 0.01, 0.05), sca_dft(x, 0.01, 0.05))
    _same(spectral_component_analysis_bp(x, 0.01, 0.05), sca_bp(x, 0.01, 0.05))
    _same(spectral_component_analysis_ma(x, 0.03, 0.02, 2), sca_ma(x, 0.03, 0.02, 2))


def test_linearly_dependent_channels_run():
    # not a supported use case (the components in the common null space are undefined); only checks
    # that the functions run
    rng = np.random.default_rng(5)
    x = rng.standard_normal((3, 3)) @ rng.standard_normal((3, 1000))
    x = np.vstack([x, x[1]])
    assert np.all(np.isfinite(nsca(x, np.arange(600, 800), np.arange(1000))[0]))
    assert np.all(np.isfinite(sca_dft(x, 0.04, 0.06)[0]))


def test_amuse_separates_sources_with_distinct_autocorrelations():
    from scipy.signal import lfilter

    rng = np.random.default_rng(6)
    T = 6000
    t = np.arange(T)
    s = np.vstack([np.sin(2 * np.pi * 0.011 * t), lfilter([1], [1, -0.8], rng.standard_normal(T)),
                   rng.standard_normal(T)])
    s = s - s.mean(axis=1, keepdims=True)
    x = np.array([[1, 0.7, -0.4], [-0.5, 1, 0.6], [0.3, -0.6, 1]]) @ s
    y, W, A, lam = amuse(x, 4)
    assert np.all(np.diff(lam) <= 0)
    np.testing.assert_allclose(W @ A, np.eye(3), atol=1e-9)
    np.testing.assert_array_equal(y, W @ x)
    G = np.abs(np.corrcoef(y, s)[:3, 3:])  # |correlation| of components (rows) and sources
    assert G.max(axis=1).min() > 0.99  # each component matches one source
    assert np.all(G.max(axis=0) > 0.99)  # and every source is recovered
    assert np.argmax(G[0]) == 0  # the sinusoid has the largest autocorrelation at lag 4
    np.testing.assert_allclose(np.sum((W @ (x @ x.T / T)) * W, axis=1), np.ones(3), rtol=1e-10)


@pytest.mark.parametrize("tau", [0, -1, 1.5, 100, [1, 2], "a", True])
def test_amuse_lag_validation(tau):
    with pytest.raises(ValueError):
        amuse(np.random.default_rng(0).standard_normal((2, 100)), tau)
