"""
column_subspace_angle - Pairwise angles between the columns of two matrices, with summary statistics.

Revision History:
    2015: First release.
    2023: Renamed from deprecated version ColumnSubspaceAngle().
    2026: Python port; the cosine is clamped to [-1, 1] (rounding gave complex/NaN angles for
        parallel columns).
    2026: MATLAB fixed to give NaN angles and statistics for an all-zero column, as here; results
        unchanged here
    2026 (v5.1.0): A 1-D array is one column vector (one direction of dimension M); it was read
        as a 1 x M matrix (M one-dimensional columns), giving 0/180/NaN angles.

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def column_subspace_angle(A, B):
    """Pairwise angles between the columns of two matrices, with summary statistics.

    Computes the angle between every column a_i of A and every column b_j of
    B, each column being taken as a direction in R^M::

        ang[i, j] = arccos( a_i' b_j / (||a_i|| ||b_j||) )   (in degrees)

    and returns the minimum, maximum, mean and median of these N1*N2 angles.
    The angles lie in [0, 180] degrees and depend on the column signs
    (antiparallel columns give 180). They are not the principal angles between the
    subspaces spanned by A and B (see subspace_principal_angles); they compare
    individual columns, e.g. the mixing vectors (lead-field directions) of
    sources estimated by two separation methods.

    Parameters
    ----------
    A : array_like
        M x N1 matrix (N1 column vectors); a 1-D array is one column vector (M x 1).
    B : array_like
        M x N2 matrix (N2 column vectors); a 1-D array is one column vector (M x 1).

    Returns
    -------
    ang : ndarray
        N1 x N2 angles in degrees.
    theta_min, theta_max, theta_mean, theta_med : float
        Minimum, maximum, mean and median of ang (degrees).

    Raises
    ------
    ValueError
        A and B do not have the same number of rows.

    Notes
    -----
    An all-zero column has no direction: its angles are NaN, and so are the
    summary statistics.
    """
    # A 1-D array is one column (one direction), not a one-row matrix
    A = np.asarray(A, dtype=float)
    A = A[:, None] if A.ndim == 1 else np.atleast_2d(A)
    B = np.asarray(B, dtype=float)
    B = B[:, None] if B.ndim == 1 else np.atleast_2d(B)
    if A.shape[0] != B.shape[0]:
        raise ValueError("A and B should have the same number of rows")
    # Normalized inner product (cosine) of each pair of columns
    ang = np.zeros((A.shape[1], B.shape[1]))
    for i in range(A.shape[1]):
        for j in range(B.shape[1]):
            a, b = A[:, i], B[:, j]
            c = np.clip((a @ b) / np.sqrt((a @ a) * (b @ b)), -1, 1)  # rounding can give |c| > 1
            ang[i, j] = 180 * np.arccos(c) / np.pi  # degrees
    return ang, np.min(ang), np.max(ang), np.mean(ang), np.median(ang)
