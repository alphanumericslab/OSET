"""
random_mat_max_col_space_ang - Random matrix pair with a bounded principal angle between their column subspaces.

Revision History:
    2008: First release.
    2023: Documented and renamed from deprecated version RandomMatrices.
    2026: Python port. A pair found on the last allowed trial is returned (it was discarded);
        ValueError for an undefined flag and at least one trial for any angle.

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import rand, randn
from oset.generic.linear_algebra.rotation_matrix_3d import rotation_matrix_3d


def _principal_angles(A, B):
    """Principal angles (degrees, ascending) between the column spaces of A and B.

    Reduced QR of both matrices, then the singular values of Qa' Qb (the cosines,
    clamped to [-1, 1] against rounding), as in subspace_principal_angles.
    """
    Qa, _ = np.linalg.qr(A)
    Qb, _ = np.linalg.qr(B)
    s = np.clip(np.linalg.svd(Qa.T @ Qb, compute_uv=False), -1, 1)
    return np.arccos(s) * 180 / np.pi


def random_mat_max_col_space_ang(angle, dim1, dim2, flag, Kmax=None):
    """Random matrix pair with a bounded principal angle between their column subspaces.

    Generates random matrices A and B whose column subspaces have all their
    principal angles below (flag = 0) or above (flag = 1) a given angle, by
    rejection sampling: random pairs are drawn and their principal angles
    computed (QR of both matrices, then SVD of Qa' Qb, see
    subspace_principal_angles) until the condition holds or Kmax trials are
    used. Typical use: test pairs of mixing matrices (e.g. lead-field
    subspaces) with a controlled overlap, for benchmarking subspace estimation
    or source separation.

    - flag = 0 (backward-compatible mode): A is dim1 x 3 standard normal and
      B = R A, where R scales the first dim1 - 3 coordinates by uniform random
      factors in (0, 1) and rotates the last 3 coordinates with
      rotation_matrix_3d by three angles uniform in [0, angle]. Pairs whose
      largest principal angle exceeds angle are rejected.
    - flag = 1 (general mode): A and B are independent dim1 x dim2 standard
      normal matrices; pairs whose smallest principal angle is below angle
      are rejected.

    Parameters
    ----------
    angle : float
        Angle bound (degrees). flag 0: the largest principal angle does not
        exceed ``angle``; flag 1: the smallest principal angle is at least
        ``angle``.
    dim1 : int
        Number of rows of A and B (dim1 >= 3 for flag 0).
    dim2 : int
        Number of columns of A and B (used by flag 1 only).
    flag : int
        Generation technique, 0 (backward-compatible mode, maximum angle) or 1
        (general mode, minimum angle); see above.
    Kmax : int, optional
        Maximum number of trials before giving up. Default (None): 10000.

    Returns
    -------
    A, B : ndarray or None
        The matrices (dim1 x dim2; dim1 x 3 for flag 0), or None if no pair
        was found within Kmax trials.
    ang : ndarray or None
        Principal angles (degrees) between the column subspaces of A and B, in
        ascending order, or None.

    Raises
    ------
    ValueError
        Undefined flag.

    Notes
    -----
    - If no pair satisfies the condition within Kmax trials, a warning is
      issued and None is returned for A, B and ang (MATLAB: empty outputs).
      At least one trial is always made.
    - For flag 1, two dim2-dimensional subspaces of R^dim1 intersect when
      2*dim2 > dim1 (smallest angle 0); any angle > 0 then fails. Large
      minimum angles are rare for random subspaces and may need a large Kmax.
    - Uses the OSET random generator (oset.generic.random.rng(seed) reproduces
      MATLAB's rng(seed); uniform draws match MATLAB).

    Examples
    --------
    Two 2-dimensional subspaces of R^8 at least 60 degrees apart:

    >>> from oset.generic.random import rng
    >>> rng(1)
    >>> A, B, ang = random_mat_max_col_space_ang(60, 8, 2, 1)
    """
    Kmax = 10000 if Kmax is None else Kmax
    k = 0
    A = B = ang = None
    if flag == 0:
        ang = np.full(3, np.inf)  # at least one trial
        while np.max(ang) > angle and k < Kmax:
            A = randn(dim1, 3)
            # Random scaling of the first dim1 - 3 coordinates and rotation of the last 3
            phis = [np.pi * angle * rand() / 180 for _ in range(3)]
            top = np.diag(rand(dim1 - 3)) @ np.eye(dim1 - 3, dim1)
            bottom = np.hstack([np.zeros((3, dim1 - 3)), rotation_matrix_3d(*phis)])
            B = np.vstack([top, bottom]) @ A
            ang = _principal_angles(A, B)
            k += 1
    elif flag == 1:  # General technique: independent Gaussian matrices
        ang = np.full(3, -np.inf)  # at least one trial
        while np.min(ang) < angle and k < Kmax:
            A = randn(dim1, dim2)
            B = randn(dim1, dim2)
            ang = _principal_angles(A, B)
            k += 1
    else:
        raise ValueError("Undefined flag")
    if (flag == 0 and np.max(ang) > angle) or (flag == 1 and np.min(ang) < angle):  # not found
        warnings.warn(f"Giving up. Requested angle not within {Kmax} iterations.", stacklevel=2)
        return None, None, None
    return A, B, ang
