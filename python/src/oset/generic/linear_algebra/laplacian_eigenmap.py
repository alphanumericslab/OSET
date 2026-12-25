"""
laplacian_eigenmap - Laplacian eigenmap embedding of a set of positive definite matrices.

Revision History:
    2020: First release.
    2023: Renamed from deprecated version LaplacianEigenmap().
    2026: Python port.

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import eigvals


def laplacian_eigenmap(C, kappa):
    """Laplacian eigenmap embedding of a set of positive definite matrices.

    Embeds K symmetric positive definite matrices C_1, ..., C_K (e.g. the
    spatial covariance matrices of K multichannel ECG or EEG segments) in a
    low-dimensional space where similar matrices are close, as follows:

    1. Distance: the squared affine-invariant Riemannian distance between C_i
       and C_j, delta[i, j] = sum_n log(lambda_n)^2, with lambda_n the
       generalized eigenvalues of the pair (C_i, C_j); it is invariant to any
       invertible linear transformation of the channels.
    2. Similarity: a Gaussian kernel exp(-delta/epsilon), with the scale
       epsilon = kappa times the median of the pairwise distances.
    3. Embedding: eigendecomposition of the normalized similarity matrix
       D^(-1/2) similarity D^(-1/2), with D the diagonal matrix of the row
       sums (degrees). Its eigenvectors, in descending order of eigenvalue,
       are those of the normalized graph Laplacian
       I - D^(-1/2) similarity D^(-1/2) in ascending order; the first one
       (eigenvalue 1) is trivial (it is proportional to sqrt of the degrees)
       and the next ones give the embedding coordinates of the K matrices
       (Belkin and Niyogi use D^(-1/2) V, the generalized eigenvectors of the
       Laplacian).

    Parameters
    ----------
    C : array_like
        N x N x K array of K symmetric positive definite matrices.
    kappa : float
        Positive scale factor of the kernel width, relative to the median
        pairwise distance (e.g. 1).

    Returns
    -------
    V : ndarray
        K x K eigenvectors (columns) of the normalized similarity matrix, in
        descending order of eigenvalue.
    d : ndarray
        Eigenvalues in descending order (K,), in (-1, 1].
    delta : ndarray
        K x K matrix of squared Riemannian distances.
    similarity : ndarray
        K x K similarity (kernel) matrix exp(-delta/epsilon).
    epsilon : float
        Kernel scale, kappa times the median of the pairwise distances.

    Notes
    -----
    - A singular (positive semidefinite) matrix has zero or infinite
      generalized eigenvalues with the others; its distances are then Inf.
    - Eigenvectors are defined up to a sign.

    References
    ----------
    M. Belkin and P. Niyogi, "Laplacian eigenmaps for dimensionality reduction
    and data representation," Neural Computation, vol. 15, no. 6,
    pp. 1373-1396, 2003, doi:10.1162/089976603321780317.

    X. Pennec, P. Fillard and N. Ayache, "A Riemannian framework for tensor
    computing," International Journal of Computer Vision, vol. 66, no. 1,
    pp. 41-66, 2006, doi:10.1007/s11263-005-3222-z.
    """
    C = np.asarray(C, dtype=float)
    K = C.shape[2]
    # Pairwise squared affine-invariant Riemannian distances
    delta = np.zeros((K, K))
    for i in range(K - 1):
        for j in range(i + 1, K):
            lam = eigvals(C[:, :, i], C[:, :, j])  # generalized eigenvalues of the pair
            delta[i, j] = delta[j, i] = np.sum(np.log(np.abs(lam)) ** 2)
    # Gaussian kernel with a width relative to the median distance between distinct pairs
    epsilon = kappa * np.median(delta[np.triu_indices(K, 1)])
    similarity = np.exp(-delta / epsilon)
    # Degree-normalized similarity D^(-1/2) similarity D^(-1/2); its leading eigenvectors are the
    # smoothest eigenvectors of the normalized graph Laplacian
    S = np.diag(1 / np.sqrt(np.sum(similarity, axis=1)))
    M = S @ similarity @ S
    d, V = np.linalg.eigh((M + M.T) / 2)  # symmetric up to rounding
    order = np.argsort(-d, kind="stable")
    return V[:, order], d[order], delta, similarity, epsilon
