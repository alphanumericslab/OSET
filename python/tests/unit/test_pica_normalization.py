"""Normalization of the PiCA matrices (matlab_issues item 212): pica_matrices,
pica_matrices_double_peaks and pica average their covariances over the reference samples of each
rhythm (A and B over NN1, AA over NN2; sample estimates of the expectations of the PiCA definition),
and legacy=True returns the former sums. Mirrored by matlab/tests/unit/test_pica_normalization.m.
"""

import numpy as np
import pytest

from oset.bss.periodic import pica, pica_matrices, pica_matrices_double_peaks
from oset.ecg.phase import find_in_phase_samples, phase_calculator, synchronous_phase_samples
from oset.generic.linear_algebra._gevd import gevd_spd

pytestmark = pytest.mark.unit


def _mixture():
    """4-channel mixture of two pulse trains (periods 200 and 137 samples) and two chirps."""
    n = 4000
    p1, p2 = np.zeros(n), np.zeros(n)
    p1[49::200], p2[29::137] = 1, 1
    t = np.arange(n)
    s = np.vstack([np.convolve(p1, np.hanning(33)[1:-1], "same"),
                   np.convolve(p2, np.hanning(23)[1:-1], "same"),
                   np.sin(0.37 * t ** 1.1), np.cos(0.11 * t ** 1.2)])
    M = np.array([[1, 0.5, -0.3, 0.2], [0.4, 1, 0.6, -0.5], [-0.2, 0.3, 1, 0.7], [0.6, -0.4, 0.2, 1]])
    return M @ s, p1, p2


def _sums(x, peaks):
    """Symmetrized lagged covariance and covariance sums on the pairs of find_in_phase_samples."""
    T0, T1 = find_in_phase_samples(peaks, phase_calculator(peaks)[0])
    A, B = x[:, T0] @ x[:, T1].T, x[:, T0] @ x[:, T0].T
    return (A + A.T) / 2, (B + B.T) / 2, len(T0)


def test_pica_matrices_are_sample_averages():
    x, p1, _ = _mixture()
    As, Bs, nn = _sums(x, p1)
    A, B = pica_matrices(x, p1)
    np.testing.assert_allclose(A, As / nn, rtol=1e-12)
    np.testing.assert_allclose(B, Bs / nn, rtol=1e-12)
    A0, B0 = pica_matrices(x, p1, True)  # legacy: the sums
    np.testing.assert_allclose(A0, As, rtol=1e-12)
    np.testing.assert_allclose(B0, Bs, rtol=1e-12)
    with pytest.raises(ValueError):
        pica_matrices(x, p1, "yes")


def test_pica_matrices_double_peaks_own_sample_counts():
    x, p1, p2 = _mixture()
    As, Bs, nn1 = _sums(x, p1)
    AAs, _, nn2 = _sums(x, p2)
    assert nn1 != nn2  # 3800 and 3863 reference samples
    A, AA, B = pica_matrices_double_peaks(x, p1, p2)
    np.testing.assert_allclose(A, As / nn1, rtol=1e-12)
    np.testing.assert_allclose(B, Bs / nn1, rtol=1e-12)
    np.testing.assert_allclose(AA, AAs / nn2, rtol=1e-12)
    A0, AA0, B0 = pica_matrices_double_peaks(x, p1, p2, legacy=True)
    for M, ref in ((A0, As), (AA0, AAs), (B0, Bs)):
        np.testing.assert_allclose(M, ref, rtol=1e-12)
    # A and B are those of pica_matrices, with and without legacy
    for leg in (False, True):
        Am, Bm = pica_matrices(x, p1, leg)
        Ad, _, Bd = pica_matrices_double_peaks(x, p1, p2, leg)
        np.testing.assert_array_equal(Ad, Am)
        np.testing.assert_array_equal(Bd, Bm)
    with pytest.raises(ValueError):
        pica_matrices_double_peaks(x, p1, p2, [True, False])


def test_no_reference_sample_gives_zero_matrices():
    # RR 10 and 270 samples in a 300-sample record: NN = 300 - 140 - 260 < 0
    x = np.ones((2, 300))
    p = np.zeros(300)
    p[[9, 19, 289]] = 1
    for M in pica_matrices(x, p) + pica_matrices_double_peaks(x, p, p):
        np.testing.assert_array_equal(M, np.zeros((2, 2)))


def _pica_averages(x, p1, p2):
    T0, T1 = synchronous_phase_samples(p1)
    A1, B = x[:, T0] @ x[:, T1].T, x[:, T0] @ x[:, T0].T
    A1, B, n1 = (A1 + A1.T) / 2, (B + B.T) / 2, len(T0)
    T0, T1 = synchronous_phase_samples(p2)
    A2 = x[:, T0] @ x[:, T1].T
    return A1, (A2 + A2.T) / 2, B, n1, len(T0)


def test_pica_mode_1_compares_averaged_periodicities():
    x, p1, p2 = _mixture()
    A1, A2, B, n1, n2 = _pica_averages(x, p1, p2)
    assert n1 != n2
    y, W, _ = pica(x, p1, p2, 1)
    np.testing.assert_allclose(W, gevd_spd(A1 / n1 - A2 / n2, B / n1, True)[0], rtol=1e-9, atol=1e-12)
    # unit mean power over the reference samples of peaks1
    T0 = synchronous_phase_samples(p1)[0]
    np.testing.assert_allclose(np.mean(y[:, T0] ** 2, axis=1), np.ones(4), rtol=1e-9)
    # legacy: the sums (the rhythms weighted by n1 and n2)
    W0 = pica(x, p1, p2, 1, True)[1]
    np.testing.assert_allclose(W0, gevd_spd(A1 - A2, B, True)[0], rtol=1e-9, atol=1e-12)


def test_pica_mode_2_same_components_up_to_scale():
    # (A1/n1, A2/n2) has the generalized eigenvectors of (A1, A2): only the scale changes (the
    # regularization floor of gevd_spd is relative; A2 is indefinite here, hence the tolerance)
    x, p1, p2 = _mixture()
    A1, A2, B, n1, _ = _pica_averages(x, p1, p2)
    W = pica(x, p1, p2, 2)[1]
    Wg = gevd_spd(A1, A2, True)[0]
    Wg = Wg / np.sqrt(np.sum((Wg @ (B / n1)) * Wg, axis=1))[:, None]
    np.testing.assert_allclose(W, Wg, rtol=1e-6, atol=1e-9)
