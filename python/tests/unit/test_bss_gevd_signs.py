"""Deterministic signs of the GEVD-based component analyses (matlab_issues item 140): sca_nsca,
sca_bp, sca_dft, sca_ma (default and legacy=True) and notch_filter_sca call gevd_spd with
fix_signs=True, so the entry of largest magnitude of each row of W is positive, W differs from the
unsigned decomposition only by row signs, y = W x and A = pinv(W). Same tests in
matlab/tests/unit/test_bss_gevd_signs.m.
"""

import numpy as np
import pytest

from oset.bss import sca_bp, sca_dft, sca_ma, sca_nsca
from oset.bss._gevd import gevd_desc, sym
from oset.generic.filters.bp_filter_dft import bp_filter_dft
from oset.generic.filters.notch_filter_sca import notch_filter_sca
from oset.generic.linear_algebra._gevd import gevd_spd

pytestmark = pytest.mark.unit


def _mixture():
    """4-channel mixture of two pulse trains and two chirps (as test_bss_gevd)."""
    n = 4000
    p1, p2 = np.zeros(n), np.zeros(n)
    p1[49::200], p2[29::137] = 1, 1
    t = np.arange(n)
    s = np.vstack([np.convolve(p1, np.hanning(33)[1:-1], "same"),
                   np.convolve(p2, np.hanning(23)[1:-1], "same"),
                   np.sin(0.37 * t ** 1.1), np.cos(0.11 * t ** 1.2)])
    M = np.array([[1, 0.5, -0.3, 0.2], [0.4, 1, 0.6, -0.5], [-0.2, 0.3, 1, 0.7], [0.6, -0.4, 0.2, 1]])
    return M @ s


def _lead_signs(W):
    """Sign of the entry of largest magnitude of each row of W."""
    return np.sign(W[np.arange(W.shape[0]), np.argmax(np.abs(W), axis=1)])


def _check(out, x, W_unsigned):
    """Checks the outputs; True if the unsigned decomposition has a negative row (the old code
    then fails the test; which rows are negative depends on the LAPACK build)."""
    y, W, A = out[:3]
    assert np.all(_lead_signs(W) > 0)  # deterministic signs
    # only the row signs change: same separating vectors and ranking
    np.testing.assert_array_equal(W, W_unsigned * _lead_signs(W_unsigned)[:, None])
    np.testing.assert_array_equal(y, W @ x)
    np.testing.assert_array_equal(A, np.linalg.pinv(W))
    return bool(np.any(_lead_signs(W_unsigned) < 0))


def test_sca_bp_and_legacy_signs():
    x = _mixture()
    xf = bp_filter_dft(x, 0.01, 0.05)
    B, C = sym(xf @ xf.T), sym(x @ x.T)
    f1 = _check(sca_bp(x, 0.01, 0.05), x, gevd_spd(B, C)[0])
    f2 = _check(sca_bp(x, 0.01, 0.05, None, True), x, gevd_desc(B, C)[0])
    # f1, f2: whether the unsigned solution had a negative row (true for at least one case with the
    # reference LAPACK build, so the old code failed this test there); not asserted, since the signs
    # of an unsigned solver depend on the LAPACK build
    del f1, f2


def test_sca_dft_and_legacy_signs():
    x = _mixture()
    for legacy in (False, True):
        y, W, A = sca_dft(x, 0.01, 0.05, legacy)
        assert np.all(_lead_signs(W) > 0)
        np.testing.assert_array_equal(y, W @ x)
        np.testing.assert_array_equal(A, np.linalg.pinv(W))


def test_sca_ma_and_legacy_signs():
    x = _mixture()
    for legacy in (False, True):
        y, W, A = sca_ma(x, 0.03, 0.02, 2, legacy)
        assert np.all(_lead_signs(W) > 0)
        np.testing.assert_array_equal(y, W @ x)
        np.testing.assert_array_equal(A, np.linalg.pinv(W))


def test_sca_nsca_signs():
    x = _mixture()
    I = np.arange(1000, 2000)  # 0-based (MATLAB 1001 : 2000)
    xf = bp_filter_dft(x, 0.01, 0.05)
    B, C = sym(xf @ xf.T / xf.shape[1]), sym(x[:, I] @ x[:, I].T / len(I))
    f1 = _check(sca_nsca(x, 0.01, 0.05, I, "forward"), x, gevd_spd(B, C)[0])
    f2 = _check(sca_nsca(x, 0.01, 0.05, I, "backward"), x, gevd_spd(C, B)[0])
    # f1, f2: whether the unsigned solution had a negative row (true for at least one case with the
    # reference LAPACK build, so the old code failed this test there); not asserted, since the signs
    # of an unsigned solver depend on the LAPACK build
    del f1, f2


def test_notch_filter_sca_signs():
    # three channels: a 7.3 Hz rhythm, a chirp and 50 Hz mains, with a fixed mixing matrix
    fs = 500.0
    t = np.arange(3000) / fs
    M = np.array([[1, 0.4, -0.7], [-0.3, 1, 0.5], [0.6, -0.8, 1]])
    x = M @ np.vstack([np.sin(2 * np.pi * 7.3 * t), np.cos(2 * np.pi * (2 + 10 * t) * t),
                       np.sin(2 * np.pi * 50 * t)])
    s, W, A, B, C = notch_filter_sca(x, [50.0], [30.0], fs)
    W_unsigned = gevd_spd(B, C)[0]
    assert np.all(_lead_signs(W) > 0)
    np.testing.assert_array_equal(W, W_unsigned * _lead_signs(W_unsigned)[:, None])
    np.testing.assert_array_equal(s, W @ x)
    np.testing.assert_array_equal(A, np.linalg.pinv(W))
