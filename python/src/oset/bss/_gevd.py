"""
_gevd - Private helpers of the OSET source separation methods: matrix symmetrization and the plain
Cholesky-based generalized eigenvalue decomposition (GEVD) in descending order.

The MATLAB functions carry these steps inline: gevd_desc is the eig(B, C, 'chol') + descending
sort of the legacy paths of sca_bp, sca_dft and sca_ma (the current paths use gevd_spd of
oset.generic.linear_algebra, which regularizes a singular C). The phase-matched sample pairs of
periodic component analysis (PiCA) are computed by oset.ecg.phase.find_in_phase_samples, the lag
search shared by calculate_time_lags, pica_matrices and pica_matrices_double_peaks (the former
pm_lags helper, removed in 2026).

Revision History:
    2026: First release (Python port of the shared inline MATLAB steps)
    2026: pm_lags removed: the PiCA lag search is find_in_phase_samples, as in MATLAB

Authors:
    Reza Sameni, 2026

References:
    Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi. "Multichannel electrocardiogram
    decomposition using periodic component analysis." IEEE Transactions on Biomedical Engineering
    55, no. 8 (2008): 1935-1940.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import eigh


def sym(M):
    """Symmetric part (M + M.T)/2 of a square matrix.

    Covariance estimates such as x[:, T0] @ x[:, T1].T are not exactly symmetric (lagged products,
    rounding); the symmetric GEVD needs symmetric matrices.
    """
    return (M + M.T) / 2


def gevd_desc(B, C):
    """Plain Cholesky-based GEVD of (B, C), sorted by descending eigenvalue.

    Solves B v = d C v with scipy.linalg.eigh (as MATLAB eig(B, C, 'chol')); C must be symmetric
    positive definite, otherwise scipy raises LinAlgError (MATLAB eig(B, C, 'chol') instead falls
    back silently to the QZ algorithm, so the two languages differ in that case). No
    regularization: this is the legacy (pre-2026) GEVD; new code uses
    oset.generic.linear_algebra._gevd.gevd_spd.

    Parameters
    ----------
    B : array_like
        Symmetric numerator matrix (N x N).
    C : array_like
        Symmetric positive definite denominator matrix (N x N).

    Returns
    -------
    W : ndarray
        Extraction matrix (N x N): the generalized eigenvectors as rows, in descending eigenvalue
        order (stable for ties, as MATLAB sort(..., 'descend')), normalized to W @ C @ W.T = I.
    A : ndarray
        Mixing matrix pinv(W) (N x N).
    d : ndarray
        Generalized eigenvalues in descending order (N,).
    """
    d, V = eigh(np.atleast_2d(B), np.atleast_2d(C))
    order = np.argsort(-d, kind="stable")
    W = V[:, order].T
    return W, np.linalg.pinv(W), d[order]
