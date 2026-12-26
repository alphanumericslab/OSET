"""
sobi - Second-order blind identification (SOBI): blind source separation by joint diagonalization
of lagged covariance matrices.

License:
    Third-party algorithm: SOBI is the method of A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and
    E. Moulines (1997), with the Jacobi joint diagonalization of J.-F. Cardoso and A. Souloumiac
    (1996). This code is an independent implementation of the published method, not a port of a
    SOBI program; BSD 3-Clause license, copyright 2026, Reza Sameni and Christian Jutten (see
    LICENSE in this folder). It is kept under that license in oset/_third_party/sobi/ and called
    by oset.bss.periodic.sobi.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, E. Moulines, 1997: method
    Reza Sameni, 2026: implementation

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def _joint_diagonalization(ms, max_sweeps, tol):
    """Orthogonal V making every V.T @ M @ V as diagonal as possible (Jacobi rotations).

    ms (matrices x n x n, symmetric) is rotated in place; returns V and the number of sweeps.
    """
    n = ms.shape[1]
    v = np.eye(n)
    sweeps = 0
    for _ in range(max_sweeps):
        sweeps += 1
        rotated = False
        for p in range(n - 1):
            for q in range(p + 1, n):
                # Closed-form angle: dominant eigenvector of the 2 x 2 Gram matrix of the pair
                g = np.column_stack([ms[:, p, p] - ms[:, q, q], ms[:, p, q] + ms[:, q, p]])
                a, b = np.linalg.eigh(g.T @ g)[1][:, 1]
                if a < 0:
                    a, b = -a, -b
                c = np.sqrt((a + 1) / 2)
                s = b / np.sqrt(2 * (a + 1))
                if abs(s) > tol:
                    rotated = True

                    # Rotate the pair in every matrix, and accumulate the rotation
                    r = np.array([[c, -s], [s, c]])
                    ms[:, :, [p, q]] = ms[:, :, [p, q]] @ r
                    ms[:, [p, q], :] = r.T @ ms[:, [p, q], :]
                    v[:, [p, q]] = v[:, [p, q]] @ r
        if not rotated:
            break
    return v, sweeps


def sobi(x, n_lags=10, max_sweeps=100, tol=1e-10):
    """Second-order blind identification (SOBI) of temporally colored, mutually uncorrelated sources.

    The observations are modeled as an instantaneous mixture x(t) = A s(t) of mutually
    uncorrelated sources with different autocorrelations. The data are whitened with their
    covariance; the covariances of the whitened data at the lags 1..n_lags, which an orthogonal
    matrix makes diagonal for such sources, are symmetrized and jointly diagonalized by Jacobi
    rotations with closed-form angles (Cardoso and Souloumiac). Only second-order statistics
    are used, so Gaussian sources are separable; the sources are identifiable when no two of
    them have proportional autocorrelations over the lags. AMUSE is the special case of a
    single lag.

    Parameters
    ----------
    x : array_like
        Observations (channels x samples; any units). The channel means are removed.
    n_lags : int, optional
        Number of lags (samples): the lags 1..n_lags are used; 1 <= n_lags < samples.
        Default 10.
    max_sweeps : int, optional
        Maximum number of Jacobi sweeps over all the channel pairs (>= 1). Default 100.
    tol : float, optional
        Rotations whose sine is below tol (unitless) are skipped; the iteration stops after a
        sweep without a rotation. Default 1e-10.

    Returns
    -------
    y : ndarray
        Components (channels x samples; unitless, unit variance), y = W (x - mean(x)), ranked
        by decreasing mean autocorrelation over the lags 1..n_lags (the slowest components
        first).
    W : ndarray
        Separating matrix (channels x channels; inverse units of x), one separating vector per
        row; the entry of largest magnitude of each row is positive.
    A : ndarray
        Mixing matrix (channels x channels; units of x), the inverse of W.

    Raises
    ------
    ValueError
        If x is not a matrix with at least two samples, n_lags or max_sweeps is out of range,
        or the channels are linearly dependent (reduce the dimension first).

    References
    ----------
    A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, and E. Moulines, "A blind source separation
    technique using second-order statistics," IEEE Transactions on Signal Processing, vol. 45,
    no. 2, pp. 434-444, 1997, doi:10.1109/78.554307.

    J.-F. Cardoso and A. Souloumiac, "Jacobi angles for simultaneous diagonalization," SIAM
    Journal on Matrix Analysis and Applications, vol. 17, no. 1, pp. 161-164, 1996,
    doi:10.1137/S0895479893259546.

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.signal import lfilter
    >>> rng = np.random.default_rng(0)
    >>> s = np.array([lfilter([1], [1, -a], rng.standard_normal(20000)) for a in (0.95, 0.5, -0.6)])
    >>> y, W, A = sobi(rng.standard_normal((3, 3)) @ s)
    >>> y.shape
    (3, 20000)
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    m, n = x.shape
    if n < 2:
        raise ValueError("x must be a matrix of channels x samples, with at least two samples.")

    def is_integer(v):
        return isinstance(v, (numbers.Integral, numbers.Real)) and not isinstance(v, bool) and v == np.round(v)

    if not is_integer(n_lags) or not 1 <= n_lags < n:
        raise ValueError(f"n_lags must be a positive integer smaller than the number of samples ({n}).")
    if not is_integer(max_sweeps) or max_sweeps < 1:
        raise ValueError("max_sweeps must be a positive integer.")
    n_lags, max_sweeps = int(n_lags), int(max_sweeps)
    x = x - x.mean(axis=1, keepdims=True)

    # Whitening: the sources become an unknown rotation of z
    d, e = np.linalg.eigh(x @ x.T / n)
    if d[0] <= d[-1] * np.finfo(float).eps * m:
        raise ValueError("The channels are linearly dependent: reduce the dimension first.")
    whitener = (e / np.sqrt(d)) @ e.T
    z = whitener @ x

    # Lagged covariances of the whitened data, all diagonalized by this rotation
    ms = np.array([z[:, k:] @ z[:, :n - k].T / (n - k) for k in range(1, n_lags + 1)])

    # Symmetrized, as the covariances of uncorrelated sources are diagonal and hence symmetric
    ms = (ms + ms.transpose(0, 2, 1)) / 2
    v = _joint_diagonalization(ms, max_sweeps, tol)[0]

    # Slowest components first: the diagonals are the autocorrelations of the components
    order = np.argsort(-np.mean(np.diagonal(ms, axis1=1, axis2=2), axis=0), kind="stable")

    # Separating matrix for the original data: whitening, then rotation
    w = v[:, order].T @ whitener

    # Deterministic signs: the entry of largest magnitude of each row is positive
    rows = np.arange(m)
    w = w * np.sign(w[rows, np.argmax(np.abs(w), axis=1)])[:, None]
    return w @ x, w, np.linalg.inv(w)
