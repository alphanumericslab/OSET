"""
jade_r - Blind separation of real signals with JADE (joint approximate diagonalization of
eigenmatrices).

Licence:
    Third-party algorithm. Author and copyright: Jean-Francois Cardoso (jadeR.m, version 1.8,
    May 2005; released in the public domain since version 1.3, and BSD-like licence of the
    JADE package, see LICENSE in this folder and third_party/jade/jade.m). Ported to Python in OSET
    with attribution; kept under that licence in oset/_third_party/jade/ and called by
    oset.bss.ica.jade_r.

Revision History:
    1997-2005: jadeR (MATLAB), versions 1.0 to 1.8 (J.-F. Cardoso).
    2026: Python port.
    2026: moved from oset/bss/ica/ to oset/_third_party/jade/ (kept under its own licence); the code
          is unchanged.

Authors:
    Jean-Francois Cardoso, 1997-2005
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def jade_r(X, m=None):
    """Separating matrix of real-valued signals by JADE.

    Estimates a separating matrix ``B`` such that the rows of ``S = B @ X``
    are as statistically independent as possible, using fourth-order
    statistics (the real-valued version of J.-F. Cardoso's JADE). The method
    assumes an instantaneous linear mixture ``X = A @ S`` of independent,
    non-Gaussian sources (at most one Gaussian source) and proceeds in three
    steps:

    1. Whitening: the mean is removed and ``X`` is projected onto its m
       principal components, each scaled to unit variance. Any further
       rotation keeps the components uncorrelated, so the remaining problem
       is to find an orthogonal rotation.
    2. Cumulant matrices: for whitened data, the fourth-order cumulant tensor
       is summarized by its m(m+1)/2 "parallel slices" Q_ij (images of an
       orthonormal basis of symmetric m x m matrices), which are diagonal in
       the source coordinates.
    3. Joint diagonalization: the rotation V that maximizes the sum of the
       squared diagonal entries of all Q_ij (a contrast that approximates the
       mutual information) is found by sweeps of Jacobi (Givens) rotations
       with closed-form angles, until no angle exceeds 1e-6/sqrt(T).

    The separating matrix is ``B = V.T @ W``, with W the whitening matrix.
    Because JADE works on the cumulant statistic rather than on the samples,
    its memory grows as m**4, which limits it to a few tens of sources; for
    multichannel ECG (e.g. fetal ECG extraction from abdominal leads) this is
    ample.

    Parameters
    ----------
    X : array_like
        Real data matrix, shape (n, T): n sensors (channels) by T samples.
    m : int, optional
        Number of sources to extract (default n). Only the m most significant
        principal components are used; m must not exceed n.

    Returns
    -------
    B : ndarray
        Separating matrix, shape (m, n); ``B @ X`` are the estimated sources,
        with unit variance. The rows are sorted so that the columns of the
        mixing matrix ``pinv(B)`` have decreasing norm (most energetic
        components first), and the first column of B is non-negative (sign
        convention). This fixes the permutation and sign ambiguities of ICA in
        a reproducible way.

    Raises
    ------
    ValueError
        If ``m > n`` (MATLAB error ``jade_r:sources``).

    Notes
    -----
    - The covariance of X must have m non-zero eigenvalues; a rank-deficient
      input (e.g. duplicated or zero channels) gives inf/nan in the whitening
      step. Choose m no larger than the rank of X.
    - Only real signals are supported.
    - The result is deterministic (no random initialization). The contrast
      bookkeeping and verbose messages of the MATLAB code, which do not affect
      the result, are omitted.

    References
    ----------
    J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non Gaussian
    signals," IEE Proceedings-F, vol. 140, no. 6, pp. 362-370, 1993.

    J.-F. Cardoso, "High-order contrasts for independent component analysis,"
    Neural Computation, vol. 11, no. 1, pp. 157-192, 1999.

    Examples
    --------
    Separate two-channel mixtures of a sawtooth and a uniform noise.

    >>> import numpy as np
    >>> rng = np.random.default_rng(1)
    >>> t = np.arange(5000)
    >>> s = np.vstack([np.mod(t, 97) / 97 - 0.5, rng.random(5000) - 0.5])
    >>> x = np.array([[1, 0.5], [0.3, 1]]) @ s
    >>> B = jade_r(x)
    >>> y = B @ x  # separated (unit-variance) sources
    >>> B.shape
    (2, 2)
    """
    X = np.atleast_2d(np.asarray(X, dtype=float))
    n, T = X.shape
    m = n if m is None else int(m)
    if m > n:
        raise ValueError("jade_r: do not ask more sources than sensors")

    # Mean removal and whitening onto the m most significant principal components;
    # after whitening only an orthogonal rotation remains to be found
    X = X - X.mean(axis=1, keepdims=True)
    Ds, U = np.linalg.eigh((X @ X.T) / T)  # increasing variances
    pcs = np.arange(n - 1, n - m - 1, -1)  # m largest, by decreasing variance
    B = U[:, pcs].T / np.sqrt(Ds[pcs])[:, None]
    X = (B @ X).T  # T x m, white

    # Fourth-order cumulant matrices, stored side by side (m x m*nbcm). Symmetry
    # trick: only the m(m+1)/2 slices Q_ij with j <= i are kept, the off-diagonal
    # ones scaled by sqrt(2) (section 4.2 of the Neural Comp paper).
    nbcm = m * (m + 1) // 2
    CM = np.zeros((m, m * nbcm))
    R = np.eye(m)  # covariance of the whitened data
    col = 0
    for im in range(m):
        Xim = X[:, im]
        # Diagonal slice Q_ii = E{x_i^2 x x'} - R - 2 r_i r_i'
        Qij = ((Xim * Xim)[:, None] * X).T @ X / T - R - 2 * np.outer(R[:, im], R[:, im])
        CM[:, col:col + m] = Qij
        col += m
        for jm in range(im):
            # Off-diagonal slice, scaled by sqrt(2) for an orthonormal basis
            Xijm = Xim * X[:, jm]
            Qij = np.sqrt(2) * ((Xijm[:, None] * X).T @ X / T - np.outer(R[:, im], R[:, jm])
                                - np.outer(R[:, jm], R[:, im]))
            CM[:, col:col + m] = Qij
            col += m

    # Joint diagonalization: Jacobi sweeps over all pairs (p, q) until every
    # rotation angle is below a statistically scaled threshold
    V = np.eye(m)
    seuil = 1.0e-6 / np.sqrt(T)
    encore = True
    while encore:
        encore = False
        for p in range(m - 1):
            for q in range(p + 1, m):
                Ip = np.arange(p, m * nbcm, m)
                Iq = np.arange(q, m * nbcm, m)
                # Closed-form Givens angle that maximizes the diagonal energy of the
                # (p, q) entries jointly over all cumulant matrices
                g = np.vstack([CM[p, Ip] - CM[q, Iq], CM[p, Iq] + CM[q, Ip]])
                gg = g @ g.T
                ton = gg[0, 0] - gg[1, 1]
                toff = gg[0, 1] + gg[1, 0]
                theta = 0.5 * np.arctan2(toff, ton + np.sqrt(ton * ton + toff * toff))
                if abs(theta) > seuil:
                    encore = True
                    c, s = np.cos(theta), np.sin(theta)
                    G = np.array([[c, -s], [s, c]])
                    # Rotate V and the cumulant matrices (rows, then columns)
                    pair = [p, q]
                    V[:, pair] = V[:, pair] @ G
                    CM[pair, :] = G.T @ CM[pair, :]
                    cp, cq = CM[:, Ip].copy(), CM[:, Iq].copy()
                    CM[:, Ip] = c * cp + s * cq
                    CM[:, Iq] = -s * cp + c * cq

    # Separating matrix: whitening followed by the rotation. The rows are sorted
    # by decreasing norm of the columns of A = pinv(B) (the sources have unit
    # variance), and signs make the first column non-negative.
    B = V.T @ B
    A = np.linalg.pinv(B)
    keys = np.argsort(np.sum(A * A, axis=0), kind="stable")  # stable, as MATLAB sort
    B = B[keys[::-1], :]
    signs = np.sign(np.sign(B[:, 0]) + 0.1)  # maps a zero entry to +1
    return signs[:, None] * B
