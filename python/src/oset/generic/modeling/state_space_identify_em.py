"""
state_space_identify_em - Observation matrix and noise covariances of a linear state-space model
with known dynamics, by expectation-maximization.

Revision History:
    2026 (v5.1.0): First version.
    2026 (v5.1.1): R and Q are computed as sums of squares, without a floor in absolute units:
        the estimates scale with the units of x. An update that lowers the likelihood is not
        accepted. P0 is required when Q0 is zero.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset.generic.filters._kalman_common import rts_smoother, warn_zero_noise


def _kalman_smoother(x, A, H, Q, R, X0, P0):
    """Kalman smoother of the linear model: smoothed states and their covariances, predicted states,
    covariances of the filtered states, and the log-likelihood of the observations (NaN, with None for
    the others, when the covariance of an innovation is not positive definite)."""
    n, t = x.shape
    m = A.shape[0]
    Xbar = np.zeros((m, t))
    Xhat = np.zeros((m, t))
    Pbar = np.zeros((m, m, t))
    Phat = np.zeros((m, m, t))
    X = X0
    P = P0
    ll = -0.5 * n * t * np.log(2 * np.pi)
    for k in range(t):
        Xbar[:, k] = X
        Pbar[:, :, k] = P

        # Innovation, its covariance and its Gaussian log-likelihood
        S = H @ P @ H.T + R
        S = (S + S.T) / 2
        e = x[:, k] - H @ X
        try:
            L = np.linalg.cholesky(S)
        except np.linalg.LinAlgError:
            return None, None, None, None, np.nan  # not positive definite: no likelihood
        v = np.linalg.solve(L, e)  # normalized innovation
        ll -= 0.5 * (v @ v) + np.sum(np.log(np.diag(L)))

        # Measurement update, with the gain B' L^-1
        B = np.linalg.solve(L, H @ P)
        X = X + B.T @ v
        P = P - B.T @ B
        P = (P + P.T) / 2  # symmetric against rounding
        Xhat[:, k] = X
        Phat[:, :, k] = P

        # Prediction of the next sample
        X = A @ X
        P = A @ P @ A.T + Q
    Xs, Ps = rts_smoother(A, Xhat, Phat, Xbar, Pbar, gain="solve", symmetrize=True)
    return Xs, Ps, Xbar, Phat, ll


def _process_noise_power(A, Q, s, Ps, Xbar, Phat):
    """Sum over k of the diagonal of E{w[k] w[k]'} given all the samples, w[k] = s[k+1] - A s[k].

    With F = A Phat[k] A' and the predicted covariance F + Q, W = Q (F + Q)^-1 and G = F (F + Q)^-1 (their sum
    is the identity), w[k] has the mean W (s[k+1] - Xbar[k+1]) and the covariance W (Ps[k+1] + F) W' + G Q G'.
    Every term is a square: a small variance is not the rounded difference of the large second moments of
    s[k+1] and A s[k], and it cannot be negative.
    """
    power = np.zeros(A.shape[0])
    for k in range(s.shape[1] - 1):
        F = A @ Phat[:, :, k] @ A.T
        F = (F + F.T) / 2
        W = np.linalg.solve(F + Q, Q).T
        G = np.linalg.solve(F + Q, F).T
        w = W @ (s[:, k + 1] - Xbar[:, k + 1])
        power += w ** 2 + np.diag(W @ (Ps[:, :, k + 1] + F) @ W.T + G @ Q @ G.T)
    return power


def state_space_identify_em(x, A, H0, Q0, R0, n_iter=100, estimate_q=False, tol=1e-7, X0=None, P0=None):
    """Observation matrix and noise covariances of a linear state-space model with known dynamics, by
    expectation-maximization (EM).

    The model is

        s[k+1] = A s[k] + w[k],   cov(w) = Q,
        x[k]   = H s[k] + v[k],   cov(v) = R,

    with a known transition matrix A (for example sources with presumed AR dynamics) and Gaussian
    white noises. The unknown observation (mixing) matrix H, the observation noise covariance R
    and, on request, the diagonal of Q are the maximum-likelihood estimates given the observations
    x. Each iteration runs a Kalman smoother with the current parameters (E-step: the states and
    their covariances given all the samples) and then maximizes the expected log-likelihood in
    closed form (M-step):

        H = (sum_k x[k] E{s[k]}') (sum_k E{s[k] s[k]'})^-1,
        R = (sum_k x[k] x[k]' - H sum_k E{s[k]} x[k]') / T,
        Q_ii = (sum_k E{(s[k+1] - A s[k]) (s[k+1] - A s[k])'})_ii / (T - 1).

    The log-likelihood of the observations never decreases from one iteration to the next. R and
    Q_ii are computed as sums of squares (the power of the residuals plus that of their
    uncertainty), so they keep their precision, and their sign, in any units of x and of the states.

    Parameters
    ----------
    x : array_like
        Observations (N channels x T samples; any units), zero-mean (the model has no constant
        term), without NaN. A vector (1-D, row or column) is one channel.
    A : array_like
        State transition matrix (M x M).
    H0 : array_like
        Initial observation matrix (N x M; units of x per unit of state).
    Q0 : array_like
        Process noise covariance (M x M; squared units of the states): its value when
        estimate_q is False, its initial value otherwise (a zero variance then stays zero).
    R0 : array_like
        Initial observation noise covariance (N x N, positive definite; squared units of x).
    n_iter : int, optional
        Maximum number of EM iterations, >= 1. Default 100.
    estimate_q : bool, optional
        Also estimate the variances of the process noise; Q is then diagonal (the off-diagonal
        entries of Q0 are used in the first E-step only). Default False.
    tol : float, optional
        The iterations stop when the log-likelihood increases by less than tol times its
        magnitude. Default 1e-7.
    X0 : array_like, optional
        Mean of the first state (M values). Default (None): zeros.
    P0 : float or array_like, optional
        Covariance of the first state: a scalar (times the identity) or an M x M matrix.
        Default (None): 1e4 * trace(Q0) / M times the identity, a prior that is broad relative
        to the process noise. Required when Q0 is zero.

    Returns
    -------
    H : ndarray
        Estimated observation matrix (N x M).
    Q : ndarray
        Process noise covariance (M x M): Q0, or the estimated diagonal matrix.
    R : ndarray
        Estimated observation noise covariance (N x N, symmetric).
    s : ndarray
        Smoothed states with the returned parameters (M x T).
    loglik : ndarray
        Log-likelihood of the observations with the parameters at the start of each iteration,
        followed by that of the returned parameters (1-D, number of accepted iterations + 1).

    Raises
    ------
    ValueError
        If the sizes of A, H0, Q0, R0, X0 or P0 do not fit, x has NaN, there are fewer than two
        samples, n_iter is not a positive integer, Q0 is zero and P0 is not given, or the
        covariance of the innovations is singular with the initial parameters.

    Notes
    -----
    The states are identified up to what the known A leaves free: for a diagonal A with distinct
    entries and a fixed Q, each column of H up to its sign. The scales of H and Q are not
    separately identifiable (H s is unchanged when a state is scaled and its column divided), so
    with estimate_q the scale of each state follows the starting point.

    EM converges linearly and can need hundreds of iterations at a low signal-to-noise ratio:
    check that loglik has settled, and start from a good H0 (for example the mixing matrix of a
    source separation).

    An update that lowers the log-likelihood is a loss of numerical precision, not convergence:
    the iterations stop and the last accepted parameters are returned, with their states and
    likelihood, and with a UserWarning when the decrease is above both tol times the magnitude of
    the log-likelihood and its rounding error. This happens when the covariance of the
    observations becomes nearly singular: linearly dependent or almost noise-free channels, for
    which the likelihood has no maximum.

    A zero Q0 or R0 gives a UserWarning. With Q0 = 0 the states evolve deterministically and the
    measurements only correct the uncertainty P0 of the first state, which must be given. With
    R0 = 0 the measurements are taken as exact in the first E-step, which is singular when x has
    more channels than states.

    The MATLAB state_space_identify_em gives the same results.

    References
    ----------
    R. H. Shumway and D. S. Stoffer, "An approach to time series smoothing and forecasting using
    the EM algorithm," Journal of Time Series Analysis, vol. 3, no. 4, pp. 253-264, 1982,
    doi:10.1111/j.1467-9892.1982.tb00349.x.

    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965, doi:10.2514/3.3166.
    """
    fn = "state_space_identify_em"
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if x.shape[1] == 1 and x.shape[0] > 1:
        x = x.T  # a column vector is one channel
    n, t = x.shape
    A = np.atleast_2d(np.asarray(A, dtype=float))
    m = A.shape[0]
    if A.shape != (m, m):
        raise ValueError("A should be a square matrix (M x M).")
    H = np.array(H0, dtype=float)
    if H.ndim < 2 and H.size == n * m:
        H = H.reshape(n, m)  # a vector: one channel or one state
    if H.shape != (n, m):
        raise ValueError("H0 should be N x M (N channels of x, M states).")
    Q = np.atleast_2d(np.array(Q0, dtype=float))
    R = np.atleast_2d(np.array(R0, dtype=float))
    if Q.shape != (m, m):
        raise ValueError("Q0 should be M x M.")
    if R.shape != (n, n):
        raise ValueError("R0 should be N x N.")
    if t < 2 or not np.all(np.isfinite(x)):
        raise ValueError("x should have at least two samples and no NaN or Inf.")
    if n_iter != np.round(n_iter) or n_iter < 1:
        raise ValueError("n_iter should be a positive integer.")
    X0 = np.zeros(m) if X0 is None else np.asarray(X0, dtype=float).ravel()
    if X0.size != m:
        raise ValueError("X0 should be a vector of M values.")
    if P0 is None:
        if np.all(Q == 0):
            raise ValueError("P0 is required when Q0 is zero: the states are then deterministic and their only "
                             "uncertainty is that of the first state.")
        P0 = 1e4 * np.trace(Q) / m * np.eye(m)  # broad prior relative to the process noise
    elif np.size(P0) == 1:
        P0 = float(np.ravel(P0)[0]) * np.eye(m)
    else:
        P0 = np.asarray(P0, dtype=float)
        if P0.shape != (m, m):
            raise ValueError("P0 should be a scalar or an M x M matrix.")

    warn_zero_noise(fn, "Q0", Q0, "Q")
    warn_zero_noise(fn, "R0", R0, "R")

    s, Ps, Xbar, Phat, ll = _kalman_smoother(x, A, H, Q, R, X0, P0)
    if np.isnan(ll):
        raise ValueError("The covariance of the innovations is singular with the initial parameters: R0 should be "
                         "positive definite.")
    loglik = [ll]
    for _ in range(int(n_iter)):
        # M-step: regression of the observations on the states, with the state uncertainty; the noise covariance is
        # the power of the residuals plus that of the uncertainty of H s
        Pss = Ps.sum(axis=2)
        H_new = np.linalg.solve(s @ s.T + Pss, s @ x.T).T
        e = x - H_new @ s
        R_new = (e @ e.T + H_new @ Pss @ H_new.T) / t
        R_new = (R_new + R_new.T) / 2
        Q_new = np.diag(_process_noise_power(A, Q, s, Ps, Xbar, Phat) / (t - 1)) if estimate_q else Q

        # E-step: moments of the states given all the samples and the new parameters
        new = _kalman_smoother(x, A, H_new, Q_new, R_new, X0, P0)
        increase = new[-1] - ll
        if not increase >= 0:  # the update lowers the likelihood (or it is NaN): it is not accepted
            rounding = x.size * np.finfo(float).eps * max(abs(ll), x.size)  # of a sum of x.size terms
            if not -increase <= max(tol * abs(ll), rounding):
                warnings.warn(f"{fn}: the log-likelihood decreased (loss of numerical precision, for example with "
                              "linearly dependent or almost noise-free channels): the iterations stopped and the "
                              "last accepted parameters are returned", UserWarning, stacklevel=2)
            break
        H, Q, R = H_new, Q_new, R_new
        s, Ps, Xbar, Phat, ll = new
        loglik.append(ll)
        if increase < tol * abs(ll):
            break  # settled
    return H, Q, R, s, np.array(loglik)
