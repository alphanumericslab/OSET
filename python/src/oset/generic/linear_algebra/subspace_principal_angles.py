"""
subspace_principal_angles - Principal angles (cosines) and principal vectors between two column subspaces.

Revision History:
    2022: First release.
    2023: Renamed from deprecated version SubspaceAngles().
    2026: Python port.
    2026 (v5.1.0): A 1-D array is one column vector (a one-dimensional subspace of R^m); it was
        read as a 1 x m matrix, giving the cosine 1 for any two vectors.

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def subspace_principal_angles(A, B):
    """Principal angles (cosines) and principal vectors between two column subspaces.

    The principal angles 0 <= theta_1 <= ... <= theta_q <= pi/2 between the
    column spaces of A and B (q = n2) are defined recursively: cos(theta_k) is
    the largest u'v over unit vectors u in col(A) and v in col(B) orthogonal
    to the previous principal vectors. They are computed with the method of
    Bjorck and Golub: with orthonormal bases Qa and Qb of the two subspaces
    (reduced QR), the singular values of Qa' Qb are the cosines of the
    principal angles and its singular vectors Y and Z give the principal
    vectors U = Qa Y and V = Qb Z. A typical use is comparing the signal
    subspaces (e.g. ECG or EEG mixing matrices) estimated from two recordings
    or by two methods: all cosines near 1 mean the same subspace.

    Parameters
    ----------
    A : array_like
        m x n1 matrix whose columns span the first subspace (full column rank); a 1-D array
        is one column vector (m x 1).
    B : array_like
        m x n2 matrix whose columns span the second subspace (full column
        rank, n2 <= n1); a 1-D array is one column vector (m x 1).

    Returns
    -------
    CosTheta : ndarray
        Cosines of the principal angles in descending order (n2,). The
        principal angles are arccos(CosTheta).
    U : ndarray
        Principal vectors of the first subspace (m x n1, orthonormal
        columns); the first n2 columns pair with the columns of V.
    V : ndarray
        Principal vectors of the second subspace (m x n2, orthonormal
        columns).

    Raises
    ------
    ValueError
        A and B differ in their number of rows, or n2 > n1.

    Notes
    -----
    - The cosines are clamped to [-1, 1] against rounding.
    - The bases come from QR without pivoting: for a rank-deficient A or B
      they include arbitrary directions and the angles are meaningless.
    - Principal vectors are defined up to a sign (per pair).
    - The cosines of small angles are inaccurate (the cosine is flat near
      zero); angles below about 1e-8 rad are returned as 0.

    References
    ----------
    A. Bjorck and G. H. Golub, "Numerical methods for computing angles between
    linear subspaces," Mathematics of Computation, vol. 27, no. 123,
    pp. 579-594, 1973, doi:10.1090/S0025-5718-1973-0348991-3.

    G. H. Golub and C. F. Van Loan, Matrix Computations, 3rd ed. Baltimore,
    MD: Johns Hopkins University Press, 1996, Section 12.4.3, p. 603.
    """
    # A 1-D array is one column (a one-dimensional subspace), not a one-row matrix
    A = np.asarray(A, dtype=float)
    A = A[:, None] if A.ndim == 1 else np.atleast_2d(A)
    B = np.asarray(B, dtype=float)
    B = B[:, None] if B.ndim == 1 else np.atleast_2d(B)
    if A.shape[0] != B.shape[0]:
        raise ValueError("Column space size mismatch; A and B should have the same number of rows")
    if A.shape[1] < B.shape[1]:
        raise ValueError("Number of columns of B should not exceed the number of columns of A")
    # Orthonormal bases of the two column spaces
    Qa, _ = np.linalg.qr(A)
    Qb, _ = np.linalg.qr(B)
    # The singular values of Qa' Qb are the cosines of the principal angles; the singular vectors,
    # expressed in the original space, are the principal vectors
    Y, s, Zh = np.linalg.svd(Qa.T @ Qb)
    return np.clip(s, -1, 1), Qa @ Y, Qb @ Zh.T
