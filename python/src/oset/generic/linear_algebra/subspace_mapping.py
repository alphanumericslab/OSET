"""
subspace_mapping - Diagonal scaling and orthogonal rotation that map one matrix onto another.

Revision History:
    2025: First release.
    2026: Python port.
    2026 (v5.1.0): A 1-D array is one column vector (one basis vector of dimension m); it was
        read as a 1 x m matrix (m one-dimensional vectors).

Authors:
    Reza Sameni, 2025-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def subspace_mapping(A, B, ITR=None, mode=None):
    """Diagonal scaling and orthogonal rotation that map one matrix onto another.

    Finds the diagonal scaling S and the orthogonal matrix R that minimize the
    Frobenius norm::

        ||A - B S R||_F

    e.g. to align two bases of the same signal subspace (the mixing matrices
    or lead vectors of two recordings or two estimation methods), up to the
    per-column scale and the rotation that separation methods leave
    undetermined. The two factors are estimated alternately (block coordinate
    descent), starting from S = I; each step can only decrease the error:

    1. Given S, R solves the orthogonal Procrustes problem between B S and A:
       with the SVD S B' A = U Sigma V', R = U V'. For mode 'rotate'
       ('reflect'), if det(R) has the wrong sign, the singular vector pair of
       the smallest singular value is flipped (Kabsch/Umeyama), the closest
       matrix with det(R) = +1 (-1).
    2. Given R, ||A - B S R||_F = ||A R' - B S||_F decouples by column: the
       least-squares scale of column i is s_i = b_i' (A R')_i / (b_i' b_i).

    Parameters
    ----------
    A, B : array_like
        Matrices of equal size (m x n), e.g. n basis vectors of dimension m; a 1-D array is
        one column vector (m x 1).
    ITR : int, optional
        Number of alternating (rotation, scaling) iterations. Default (None): 1.
    mode : {'any', 'rotate', 'reflect'}, optional
        Constraint on R: 'rotate' (det(R) = +1), 'reflect' (det(R) = -1) or
        'any' (det(R) = +/-1). Default (None): 'any'.

    Returns
    -------
    S : ndarray
        n x n diagonal scaling matrix.
    R : ndarray
        n x n orthogonal matrix.
    e : float
        Frobenius norm of the final error, ||A - B S R||_F.

    Raises
    ------
    ValueError
        A and B differ in size, or the mode is unknown.

    Notes
    -----
    - The scales s_i are not constrained in sign, so B S may itself include
      reflections; the det constraint applies to R only.
    - A column of B equal to zero gives a NaN scale.

    References
    ----------
    P. H. Schonemann, "A generalized solution of the orthogonal Procrustes
    problem," Psychometrika, vol. 31, no. 1, pp. 1-10, 1966, doi:10.1007/BF02289451.

    S. Umeyama, "Least-squares estimation of transformation parameters between
    two point patterns," IEEE Transactions on Pattern Analysis and Machine
    Intelligence, vol. 13, no. 4, pp. 376-380, 1991, doi:10.1109/34.88573.

    G. H. Golub and C. F. Van Loan, Matrix Computations, 3rd ed. Baltimore,
    MD: Johns Hopkins University Press, 1996, Section 12.4.1 (rotation of
    subspaces).
    """
    # A 1-D array is one column (one basis vector), not a one-row matrix
    A = np.asarray(A, dtype=float)
    A = A[:, None] if A.ndim == 1 else np.atleast_2d(A)
    B = np.asarray(B, dtype=float)
    B = B[:, None] if B.ndim == 1 else np.atleast_2d(B)
    if A.shape != B.shape:
        raise ValueError("A and B must have the same size")
    ITR = 1 if ITR is None else ITR
    mode = mode or "any"
    if mode not in ("any", "rotate", "reflect"):
        raise ValueError("Undefined mode")
    # Alternating minimization, starting from no scaling
    S = np.eye(A.shape[1])
    for _ in range(ITR):
        # Orthogonal Procrustes step for the current scaling
        U, sig, Vh = np.linalg.svd(S @ B.T @ A)
        V = Vh.T
        R = U @ V.T
        d = np.linalg.det(R)
        # Wrong determinant: flip the singular vector of the smallest singular value
        if (mode == "rotate" and d < 0) or (mode == "reflect" and d > 0):
            i = int(np.argmin(sig))
            V[:, i] = -V[:, i]
            R = U @ V.T
        # Least-squares scaling of each column of B for the current rotation
        S = np.diag(np.diag(B.T @ A @ R.T) / np.diag(B.T @ B))
    return S, R, float(np.linalg.norm(A - B @ S @ R, "fro"))
