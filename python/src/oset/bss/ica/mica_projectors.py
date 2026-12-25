"""
mica_projectors - Multidimensional independent component analysis (MICA)
projection matrices from an estimated mixing matrix.

Revision History:
    2023: First release (MATLAB).
    2026: Python port; moved to oset.bss.ica (same name).

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def mica_projectors(A):
    """Multidimensional ICA (MICA) projection matrices.

    Given an n x n mixing matrix ``A``, estimated for example by independent
    component analysis (ICA) of mixtures that follow the model ``x = A @ s``,
    returns the projectors that split ``x`` into the sum of its
    per-component contributions, ``x = sum_p x_p``, with
    ``x_p = P_tilde[p] @ x = A[:, p] * s[p]``. Each ``x_p`` is the
    multichannel signal that component p alone would produce on the sensors
    (e.g. the maternal or fetal ECG part of abdominal recordings), so groups
    of components can be added to reconstruct a multidimensional subspace, as
    proposed by Cardoso for MICA.

    Method: ``P[p] = a_p a_p' / (a_p' a_p)`` is the orthogonal projector onto
    the p-th column ``a_p`` of ``A``. Their sum ``S = sum_p P[p] = A D A'``,
    with ``D = diag(1/||a_p||^2)``, is invertible when ``A`` is, and the
    oblique projectors ``P_tilde[p] = P[p] @ inv(S)`` satisfy
    ``P_tilde[p] = a_p b_p'``, with ``b_p'`` the p-th row of ``inv(A)``, and
    ``sum_p P_tilde[p] = I``. ``S`` is inverted with ``pinv`` for robustness
    to an ill-conditioned ``A``.

    Parameters
    ----------
    A : array_like
        Estimated mixing matrix of the ICA model, shape (n, n) (columns are
        the spatial signatures of the components); e.g. ``pinv(W)`` for a
        separating matrix ``W``.

    Returns
    -------
    P_tilde : list of ndarray
        n oblique projectors, each (n, n); ``P_tilde[p] @ x`` is the
        contribution of component p to the observations ``x``.
    P : list of ndarray
        n orthogonal rank-one projectors onto the columns of ``A``, each
        (n, n), used to build ``P_tilde``.

    Notes
    -----
    - A zero column of ``A`` gives nan projectors (division by its zero norm).
    - The projectors are invariant to the scale and sign of the columns of
      ``A``, so the ICA scale and sign ambiguities do not affect ``x_p``.

    References
    ----------
    J.-F. Cardoso, "Multidimensional independent component analysis," Proc.
    IEEE International Conference on Acoustics, Speech and Signal Processing
    (ICASSP'98), vol. 4, pp. 1941-1944, 1998. doi: 10.1109/ICASSP.1998.681443

    Examples
    --------
    >>> import numpy as np
    >>> A = np.array([[1.0, 0.5], [0.2, 1.0]])
    >>> P_tilde, P = mica_projectors(A)
    >>> np.allclose(P_tilde[0] + P_tilde[1], np.eye(2))
    True
    >>> s = np.array([2.0, -1.0])
    >>> np.allclose(P_tilde[0] @ (A @ s), A[:, 0] * s[0])
    True
    """
    A = np.atleast_2d(np.asarray(A, dtype=float))
    # Orthogonal projectors onto the columns of A
    P = [np.outer(a, a) / (a @ a) for a in A.T]
    # Oblique projectors P[k] @ inv(S) = A[:, k] inv(A)[k, :]; these sum to I
    S_inv = np.linalg.pinv(sum(P))
    return [p @ S_inv for p in P], P
