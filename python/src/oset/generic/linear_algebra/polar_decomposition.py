"""
polar_decomposition - Polar decomposition of a square (complex) matrix.

Revision History:
    2019: First release.
    2023: Renamed from deprecated version PolarDecomposition.
    2026: Python port.

Authors:
    Reza Sameni, 2019-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def polar_decomposition(A, mode=None):
    """Polar decomposition of a square (complex) matrix.

    Factors A into a unitary matrix Q and a positive semidefinite Hermitian
    matrix P::

        A = Q P   (right mode, P = (A^H A)^(1/2))
        A = P Q   (left mode,  P = (A A^H)^(1/2))

    the matrix analogue of z = exp(i theta) |z|. The factors are obtained from
    the SVD A = U S V^H: Q = U V^H (the same in both modes) and P = V S V^H
    (right) or P = U S U^H (left). Q is the unitary (for real A, orthogonal)
    matrix nearest to A in the Frobenius norm, e.g. the pure
    rotation/reflection part of a linear transformation between two sets of
    leads, with P its stretching part.

    Parameters
    ----------
    A : array_like
        Square (real or complex) matrix (n x n).
    mode : {'right', 'left'}, optional
        'right' (A = Q P) or 'left' (A = P Q). Default (None): 'right'.

    Returns
    -------
    Q : ndarray
        Unitary matrix (n x n).
    P : ndarray
        Positive semidefinite Hermitian matrix (n x n).

    Raises
    ------
    ValueError
        A is not square, or the mode is unknown.

    Notes
    -----
    P is always unique; Q is unique when A is nonsingular.

    References
    ----------
    N. J. Higham, "Computing the polar decomposition - with applications,"
    SIAM Journal on Scientific and Statistical Computing, vol. 7, no. 4,
    pp. 1160-1174, 1986, doi:10.1137/0907079.
    """
    A = np.atleast_2d(np.asarray(A))
    if A.shape[0] != A.shape[1]:
        raise ValueError("Input matrix should be square")
    mode = mode or "right"
    if mode not in ("right", "left"):
        raise ValueError("Unknown mode")
    # Both factors from the SVD A = U S V^H: the unitary factor drops the singular values, the
    # Hermitian factor carries them in the right (V) or left (U) basis
    U, s, Vh = np.linalg.svd(A)
    V = Vh.conj().T
    Q = U @ Vh
    P = (V * s) @ Vh if mode == "right" else (U * s) @ U.conj().T
    return Q, P
