"""Spectral/periodic component analysis variants, EASI and MICA."""

import numpy as np
import pytest

from oset._compat import rng as oset_rng
from oset.bss.ica import easi, mica_projectors
from oset.bss.nonstationary import sca_nsca
from oset.bss.periodic import (
    calculate_time_lags,
    pica_matrices,
    pica_matrices_double_peaks,
)
from oset.bss.spectral import (
    sca_bp,
    sca_dft,
    sca_ma,
)
from oset.ecg.phase import phase_calculator
from oset.generic.filters import notch_filter_sca

pytestmark = pytest.mark.unit
rng = np.random.default_rng(0)
N = 2000
t = np.arange(N)
TONE = np.sin(2 * np.pi * 0.05 * t)
S = np.vstack([TONE, rng.standard_normal(N), rng.standard_normal(N)])
X = rng.standard_normal((3, 3)) @ S


@pytest.mark.parametrize("f", [
    lambda: sca_dft(X, 0.04, 0.06),
    lambda: sca_bp(X, 0.04, 0.06),
    lambda: sca_ma(X, 0.05, 0.02, 2),
])
def test_sca_ranks_in_band_source_first(f):
    y, W, A = f()
    assert abs(np.corrcoef(y[0], TONE)[0, 1]) > 0.95
    np.testing.assert_allclose(W @ A, np.eye(3), atol=1e-8)


def test_sca_options():
    with pytest.raises(NotImplementedError):
        sca_bp(X, 0.04, 0.06, "DESIGN_FILTER")
    y, _W, _A = sca_nsca(X, 0.04, 0.06, np.arange(100, 400), "forward")
    assert y.shape == X.shape
    with pytest.raises(ValueError):
        sca_nsca(X, 0.04, 0.06, np.arange(10), "sideways")


def test_sca_notch_filter_isolates_mains():
    mains = np.sin(2 * np.pi * 50 * t / 500)
    x = rng.standard_normal((3, 1)) * mains + 0.1 * rng.standard_normal((3, N))
    s, _W, _A, _B, _C = notch_filter_sca(x, [50], [30], 500)
    assert abs(np.corrcoef(s[-1], mains)[0, 1]) > 0.95  # mains has the lowest notch residual


def test_pica_helpers():
    peaks = np.zeros(N)
    peaks[50::100] = 1
    phase, _ = phase_calculator(peaks)
    T0, T1 = calculate_time_lags(peaks, phase)
    np.testing.assert_array_equal(T1 - T0, 100)
    A, _B = pica_matrices(X, peaks)
    np.testing.assert_allclose(A, A.T)
    A2, AA, _B2 = pica_matrices_double_peaks(X, peaks, peaks)
    np.testing.assert_allclose(A2, AA)


def test_mica_projectors_sum_to_identity():
    A = rng.standard_normal((4, 4))
    Pt, P = mica_projectors(A)
    np.testing.assert_allclose(sum(Pt), np.eye(4), atol=1e-10)
    assert len(P) == 4


def test_easi_separates():
    oset_rng(1)
    s = np.vstack([np.sign(np.sin(0.05 * t)), rng.uniform(-1.7, 1.7, N)])
    x = np.array([[1.0, 0.6], [0.4, 1.0]]) @ s
    y, _B, conv = easi(np.tile(x, 3), 2, 0.005, 1)
    corr = np.abs(np.corrcoef(np.vstack([y[:, -N:], s]))[:2, 2:])
    assert np.all(np.max(corr, axis=1) > 0.9) and conv.shape == (3 * N,)


def test_pica_mode_2_with_indefinite_second_matrix():
    # legacy=True (the implementation before 2026, matlab_issues item 132): the lagged covariance of
    # the second peak train is not positive definite in general: MATLAB's eig(A, AA, 'chol') then
    # uses the QZ algorithm (no error); Python does the same
    from oset.bss.periodic import pica
    from oset.bss.periodic.pica import _lagged
    n = 4000
    p1, p2 = np.zeros(n), np.zeros(n)
    p1[49::200], p2[29::137] = 1, 1
    t = np.arange(n)
    s = np.vstack([np.convolve(p1, np.hanning(33)[1:-1], "same"), np.convolve(p2, np.hanning(23)[1:-1], "same"),  # MATLAB hanning(31), (21)
                   np.sin(0.37 * t ** 1.1), np.cos(0.11 * t ** 1.2)])
    x = np.array([[1, 0.5, -0.3, 0.2], [0.4, 1, 0.6, -0.5], [-0.2, 0.3, 1, 0.7], [0.6, -0.4, 0.2, 1]]) @ s
    assert np.linalg.eigvalsh(_lagged(x, p2)[0]).min() < 0
    y, W, A = pica(x, p1, p2, 2, legacy=True)
    assert y.shape == x.shape and np.isrealobj(y) and np.all(np.isfinite(y))
    np.testing.assert_allclose(y, np.real(W @ x))
    np.testing.assert_allclose(W @ A, np.eye(4), atol=1e-8)
    # values of the MATLAB function on the same data (R2024b)
    np.testing.assert_allclose(W, [[-0.9262, 1, -0.9893, 0.5501], [-0.8704, 0.5021, -0.7550, 1],
                                   [1, -0.9722, 0.3276, -0.9076], [-0.4036, 0.7380, -0.7645, 1]], atol=1e-4)


def test_spectral_component_analysis_dft_band_bins():
    # matlab_issues item 135: the band fl = fu = k/L is DFT bin k (it was bin k - 1)
    L, k = 1000, 50
    s1 = np.sin(2 * np.pi * k * np.arange(L) / L)
    x = np.vstack([np.random.default_rng(1).standard_normal(L), s1])
    y, _W, _A = sca_dft(x, k / L, k / L)
    assert abs(np.corrcoef(y[0], s1)[0, 1]) > 0.999
