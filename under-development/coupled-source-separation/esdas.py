"""
esdas - Separation of dynamically coupled sources with presumed dynamics.

Revision History:
    2026 (v5.1.0): First version (under development: see the README of this folder).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import solve_discrete_lyapunov
from scipy.optimize import least_squares


def _inv_sqrt(c):
    """Inverse square root of a symmetric positive definite matrix."""
    d, e = np.linalg.eigh((c + c.T) / 2)
    return (e / np.sqrt(d)) @ e.T if d[0] > 1e-12 else None


def esdas(x, A, n_lags=10, n_init=5, seed=None):
    """Separation of dynamically coupled sources with presumed dynamics (ESDAS).

    The sources follow s[k+1] = A s[k] + w[k] with a known stable A, whose off-diagonal entries are
    the couplings between sources, and are observed as x[k] = H s[k] + v[k] in white noise of
    unknown spatial covariance. Coupled sources are correlated, which violates the assumption of
    ICA and SOBI. ESDAS (exact stationary dynamics, approximate separation) fits the separating
    matrix W and the innovation variances q to the lagged covariances C(tau), tau >= 1, which are
    free of the white noise:

        min sum_tau || P^(-1/2) (W C(tau) W' - A^tau P) P^(-1/2) ||_F^2,
        P = A P A' + diag(q),  sum(q) = number of sources.

    With more channels than sources the data are first projected on the signal subspace, the
    dominant left singular vectors of the stacked lagged covariances.

    Parameters
    ----------
    x : array_like, shape (N, samples)
        Observations (any units).
    A : array_like, shape (M, M)
        Presumed state matrix, stable and invertible, M <= N; A[i, j] is the effect of source j on
        source i.
    n_lags : int, optional
        Number of lags, at least 2. Default 10.
    n_init : int, optional
        Random initial points of the nonconvex fit; the best solution is kept. Default 5.
    seed : int or numpy.random.Generator, optional
        Seed of the initial points. Default (None): a different draw at every call, so the result
        can differ from one call to the next when the fit has several minima.

    Returns
    -------
    s : ndarray, shape (M, samples)
        Source estimates W (x - mean(x)).
    H : ndarray, shape (N, M)
        Mixing matrix.
    W : ndarray, shape (M, N)
        Separating matrix.
    info : dict
        'q' (innovation variances), 'P' (source covariance), 'R' (noise covariance, projected on the
        positive semidefinite cone), 'cost' (criterion) and 'costs' (of all initial points).

    Notes
    -----
    The sources are identified up to one scale and sign per group of coupled sources. Two uncoupled
    sources with the same pole cannot be separated, and an isolated two-source feedback loop has a
    second solution with the same fit.

    TODO: under development. The criterion is nonconvex and the result depends on the random
    initial points; the method has no published reference to check it against, no MATLAB version
    and no test on recorded data (see the README of this folder).
    """
    x = np.asarray(x, dtype=float)
    A = np.atleast_2d(np.asarray(A, dtype=float))
    m = A.shape[0]
    n = x.shape[0]
    if n < m or n_lags < 2:
        raise ValueError("at least as many channels as sources, and two lags, are required")
    if np.max(np.abs(np.linalg.eigvals(A))) >= 1 or abs(np.linalg.det(A)) < 1e-12:
        raise ValueError("A must be stable and invertible")
    rng = np.random.default_rng(seed)

    # Lagged covariances C(k) = E{x[n + k] x[n]'}
    xc = x - x.mean(axis=1, keepdims=True)
    t = xc.shape[1]
    C = [xc[:, k:] @ xc[:, :t - k].T / (t - k) for k in range(n_lags + 1)]

    # Signal subspace from the lags >= 1 only, on which the white noise has no effect
    if n == m:
        U = np.eye(n)
    else:
        stacked = np.hstack(C[1:] + [c.T for c in C[1:]])
        U = np.linalg.svd(stacked)[0][:, :m]

    # Covariances and powers of A that appear in the criterion
    Cr = np.array([U.T @ c @ U for c in C])
    powers = np.array([np.linalg.matrix_power(A, k) for k in range(1, n_lags + 1)])

    def innovations(theta):
        e = np.exp(theta - theta.max())
        return m * e / e.sum()  # positive, with a fixed sum that sets the global scale

    def residuals(p):
        # Stationary source covariance for these innovation variances
        P = solve_discrete_lyapunov(A, np.diag(innovations(p[m * m:])))
        Pi = _inv_sqrt(P)
        if Pi is None:
            return np.full(m * m * n_lags, 1e3)

        # Model mismatch at every lag >= 1, in units of the source covariance
        W = p[:m * m].reshape(m, m)
        return (Pi @ (W @ Cr[1:] @ W.T - powers @ P) @ Pi).ravel()

    whitener = _inv_sqrt(Cr[0])
    if whitener is None:
        raise ValueError("the observations are rank deficient")

    # Random rotations of the whitened data, at the average source power, as initial points
    scale = np.sqrt(np.trace(solve_discrete_lyapunov(A, np.eye(m))) / m)
    fits = []
    for _ in range(max(1, n_init)):
        W0 = scale * np.linalg.qr(rng.standard_normal((m, m)))[0] @ whitener
        fits.append(least_squares(residuals, np.concatenate([W0.ravel(), np.zeros(m)]), method="lm"))

    # The criterion has local minima: keep the best fit
    fits.sort(key=lambda f: f.cost)
    p = fits[0].x

    # Back from the signal subspace to the channels
    W_sub = p[:m * m].reshape(m, m)
    W = W_sub @ U.T
    H = U @ np.linalg.inv(W_sub)
    q = innovations(p[m * m:])
    P = solve_discrete_lyapunov(A, np.diag(q))

    # Noise covariance: the part of C(0) that the sources do not explain
    d, e = np.linalg.eigh(C[0] - H @ P @ H.T)
    R = (e * np.maximum(d, 0)) @ e.T

    costs = [2 * f.cost for f in fits]  # least_squares returns half of the sum of squares
    info = {"q": q, "P": P, "R": R, "cost": costs[0], "costs": costs}
    return W @ xc, H, W, info
