"""
generalized_svd - Generalized singular value decomposition with row and column metrics.

Revision History:
    2019: First release.
    2023: Renamed from deprecated version GeneralizedSVD().
    2026: Python port.
    2026 (v5.1.0): A 1-D A is one column vector (m x 1, with a 1 x 1 column metric Y); it was
        read as a 1 x n matrix.

Authors:
    Reza Sameni, 2019-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import solve, sqrtm


def generalized_svd(A, X, Y):
    """Generalized singular value decomposition with row and column metrics.

    Decomposes A as A = U S V', where the columns of U are orthonormal in the
    metric X (U' X U = I) and those of V in the metric Y (V' Y V = I), with S
    diagonal and non-negative. This is the generalized SVD of Abdi (2007), used
    e.g. in correspondence analysis and weighted PCA, where X and Y weight the
    rows (observations) and the columns (variables) of A. It is not the joint
    decomposition of two matrices (MATLAB gsvd).

    Computation: with the symmetric square roots X^(1/2) and Y^(1/2), the ordinary
    SVD X^(1/2) A Y^(1/2) = Q S R' gives U = X^(-1/2) Q and V = Y^(-1/2) R.
    Then U S V' = A and U' X U = Q' Q = I (likewise for V).

    Parameters
    ----------
    A : array_like
        m x n matrix; a 1-D array is one column vector (m x 1; Y is then 1 x 1). Give a
        1 x n array for a single row.
    X : array_like
        m x m symmetric positive definite matrix, row metric of A.
    Y : array_like
        n x n symmetric positive definite matrix, column metric of A.

    Returns
    -------
    U : ndarray
        m x m left generalized singular vectors, U' X U = I.
    S : ndarray
        m x n diagonal matrix of generalized singular values, in descending
        order.
    V : ndarray
        n x n right generalized singular vectors, V' Y V = I.

    Notes
    -----
    Singular vectors are defined up to a common sign per pair of columns of U
    and V.

    References
    ----------
    H. Abdi, "Singular value decomposition (SVD) and generalized singular value
    decomposition (GSVD)," in N. J. Salkind (Ed.), Encyclopedia of Measurement
    and Statistics, Thousand Oaks, CA: Sage, pp. 907-912, 2007.
    """
    # A 1-D array is one column, not a one-row matrix
    A = np.asarray(A, dtype=float)
    A = A[:, None] if A.ndim == 1 else np.atleast_2d(A)
    # Map to the Euclidean metric with the symmetric square roots of the metrics
    x = np.real(sqrtm(np.atleast_2d(np.asarray(X, dtype=float))))
    y = np.real(sqrtm(np.atleast_2d(np.asarray(Y, dtype=float))))
    Q, s, Rt = np.linalg.svd(x @ A @ y)
    S = np.zeros(A.shape)  # m x n, as MATLAB svd
    S[:len(s), :len(s)] = np.diag(s)
    # Back to the original metrics: U' X U = Q' Q = I and V' Y V = R' R = I
    return solve(x, Q), S, solve(y, Rt.T)
