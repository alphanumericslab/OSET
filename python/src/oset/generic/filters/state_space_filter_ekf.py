"""
state_space_filter_ekf - Extended Kalman filter and fixed-interval smoother of a general
(nonlinear or linear) state-space model.

Revision History:
    2026 (v5.1.0): First version.
    2026 (v5.1.1): Adaptation of R: each innovation is referred to the observation noise with
        the D of its own sample. Help and warning text of a zero Q or R corrected.

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from collections import deque

import numpy as np

from oset.generic.filters._kalman_common import warn_zero_noise


def _sym_pinv(P):
    """Pseudo-inverse of a symmetric positive semidefinite matrix, from its eigenvalues (those below
    size * eps times the largest are taken as zero)."""
    d, V = np.linalg.eigh((P + P.T) / 2)
    keep = d > P.shape[0] * np.finfo(float).eps * max(d.max(), 0.0)
    return (V[:, keep] / d[keep]) @ V[:, keep].T


def state_space_filter_ekf(y, f, h, jac_f, jac_h, X0, P0, Q, R, u=None, alpha=1.0, gamma=1.0,
                           r_adapt_wlen=None, state_bounds=None):
    """Extended Kalman filter (EKF) and fixed-interval smoother (EKS) of a general state-space model.

    The model is

        X[k+1] = f(X[k], u[k], k) + B[k] w[k],      cov(w) = Q,
        y[k]   = h(X[k], u[k], k) + D[k] v[k],      cov(v) = R,

    with white, zero-mean, mutually uncorrelated noises w and v. At every sample the observation
    function is linearized around the predicted state (C = dh/dX), the state is corrected by the
    Kalman gain (covariance in the Joseph form, which stays symmetric and positive semidefinite),
    and the state function is linearized around the corrected state (A = df/dX) for the
    prediction of the next sample. A backward Rauch-Tung-Striebel pass then gives the estimates
    from all the samples. With matrices in place of the functions (f = A, h = C) the model is
    linear and the function is the standard Kalman filter and smoother.

    Channels with a NaN observation are left out of the correction of that sample (a sample with
    no observation is predicted only), so gaps are bridged by the model.

    Parameters
    ----------
    y : array_like
        Observations (N channels x T samples; any units). A vector (1-D, row or column) is one
        channel. NaN marks a missing observation.
    f : callable or array_like
        State function f(X, u, k) -> next state (M values), or the M x M matrix A of a linear
        model. X is the state (M,), u the input of the sample (U,) or None, and k the 0-based
        sample index.
    h : callable or array_like
        Observation function h(X, u, k) -> noise-free observation (N values), or the N x M
        matrix C of a linear model.
    jac_f : callable or None
        jac_f(X, u, k) -> (A, B): the derivatives of the state function with respect to the
        state (M x M) and to the process noise (M x L; the identity for additive noise).
        None when f is a matrix (A = f, B = identity).
    jac_h : callable or None
        jac_h(X, u, k) -> (C, D): the derivatives of the observation function with respect to
        the state (N x M) and to the observation noise (N x J; the identity for additive
        noise). None when h is a matrix (C = h, D = identity).
    X0 : array_like
        Initial state (M values; units of the states): the prediction of the first sample.
    P0 : float or array_like
        Covariance of X0: a scalar (times the identity) or an M x M matrix (products of the
        units of the states). A large P0 (relative to the squared states) makes the prior
        uninformative.
    Q : float or array_like
        Process noise covariance (L x L, or a scalar times the identity).
    R : float or array_like
        Observation noise covariance (J x J, or a scalar times the identity; squared units of y
        for additive noise). Its initial value when it is adapted (gamma < 1).
    u : array_like, optional
        Known inputs (U x T, one column per sample; a vector is one input). Default (None): the
        functions receive u = None.
    alpha : float, optional
        Forgetting factor, 0 < alpha <= 1. Below 1 the past samples are discounted: the gain is
        computed with alpha R and the corrected covariance is divided by alpha. Default 1 (the
        standard filter).
    gamma : float, optional
        Adaptation rate of the observation noise covariance, 0 < gamma <= 1. Below 1, after
        each fully observed sample R <- gamma R + (1 - gamma) S, with S the mean outer product
        z z' of the last r_adapt_wlen fully observed innovations e, each referred to the noise v
        with the D of its own sample, z = D^-1 e (D must then be square and invertible, and may
        change along the record). Default 1 (fixed R).
    r_adapt_wlen : int, optional
        Number of innovations averaged for the adaptation of R (samples); required when
        gamma < 1, unused otherwise. Default None.
    state_bounds : array_like, optional
        Lower and upper bounds of the states (M x 2; -inf or inf for none), to which the
        filtered and smoothed estimates are clipped (for example nonnegative concentrations).
        Default (None): no bounds.

    Returns
    -------
    Xhat : ndarray
        Filtered states (M x T; units of the states): estimates from the samples up to k.
    Xsmooth : ndarray
        Smoothed states (M x T): estimates from all the samples.
    Phat : ndarray
        Covariances of the filtered states (M x M x T).
    Psmooth : ndarray
        Covariances of the smoothed states (M x M x T).
    innovations : ndarray
        Innovations y[k] - h(predicted state) (N x T; units of y); NaN where the observation is
        missing.

    Raises
    ------
    ValueError
        If a Jacobian is missing for a function, the sizes of X0, P0, Q, R, u, state_bounds or
        of what the functions return do not fit, alpha or gamma is outside (0, 1],
        r_adapt_wlen is missing or not a positive integer with gamma < 1, or D is not square
        with gamma < 1.

    Notes
    -----
    A Q or R of zero (all entries) gives a UserWarning (not an error): with Q = 0 the states
    evolve deterministically (apart from the known inputs) and the measurements only correct the
    initial uncertainty P0 (the gain tends to zero, unless the model is unstable); with R = 0 the
    measurements are taken as exact.

    The adapted R is the average of the outer products of the innovations referred to v, whose
    expected value is R + D^-1 C P C' D^-T (the prediction error included), so it is biased
    upward by the second term.

    The EKF is a first-order approximation: the covariances are those of the linearized model,
    and the filter can diverge when the initial state is far from the truth or the functions are
    strongly nonlinear over the uncertainty of the state. With alpha < 1 or state bounds the
    covariances are no longer the exact ones of the linearized model. The smoother gain uses the
    pseudo-inverse of the predicted covariance, so states without process noise are accepted.

    The MATLAB state_space_filter_ekf gives the same results (its functions receive the 1-based
    sample index, and [] for a missing u).

    References
    ----------
    B. D. O. Anderson and J. B. Moore, Optimal Filtering, Prentice-Hall, 1979.

    R. Sameni, "Model-based prediction and optimal control of pandemics by non-pharmaceutical
    interventions," IEEE Journal of Selected Topics in Signal Processing, vol. 16, no. 2, 2022,
    doi:10.1109/JSTSP.2021.3129118 (an application of this filter to a nonlinear epidemic model).

    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965, doi:10.2514/3.3166.

    Examples
    --------
    Kalman smoother of a random walk observed in white noise (linear model given by matrices):

    >>> import numpy as np
    >>> y = np.array([0.0, 1.0, np.nan, 3.0, 4.0])
    >>> Xhat, Xsmooth, _, _, _ = state_space_filter_ekf(y, [[1.0]], [[1.0]], None, None, 0.0, 1e6, 1.0, 1e-6)
    >>> np.round(Xsmooth, 3)
    array([[0., 1., 2., 3., 4.]])
    """
    fn = "state_space_filter_ekf"
    y = np.atleast_2d(np.asarray(y, dtype=float))
    if y.shape[1] == 1 and y.shape[0] > 1:
        y = y.T  # a column vector is one channel
    N, T = y.shape
    X = np.asarray(X0, dtype=float).ravel().copy()
    M = X.size
    if M == 0:
        raise ValueError("X0 should be a vector of M >= 1 states.")
    if np.size(P0) == 1:
        P = float(np.ravel(P0)[0]) * np.eye(M)
    else:
        P = np.array(P0, dtype=float)
        if P.shape != (M, M):
            raise ValueError("P0 should be a scalar or an M x M matrix (M = the number of states in X0).")
    if not 0 < alpha <= 1:
        raise ValueError("alpha (forgetting factor) should be in (0, 1].")
    if not 0 < gamma <= 1:
        raise ValueError("gamma (adaptation rate of R) should be in (0, 1].")
    if gamma < 1:
        if r_adapt_wlen is None or r_adapt_wlen != np.round(r_adapt_wlen) or r_adapt_wlen < 1:
            raise ValueError("r_adapt_wlen (a positive integer number of samples) is required when gamma < 1.")
        recent = deque(maxlen=int(r_adapt_wlen))
    warn_zero_noise(fn, "Q", Q, "Q")
    warn_zero_noise(fn, "R", R, "R")
    Q = np.atleast_2d(np.asarray(Q, dtype=float))
    R = np.atleast_2d(np.asarray(R, dtype=float))
    if Q.shape[0] != Q.shape[1] or R.shape[0] != R.shape[1]:
        raise ValueError("Q and R should be scalars or square matrices.")
    if u is not None:
        u = np.atleast_2d(np.asarray(u, dtype=float))
        if u.shape[1] != T and u.shape[0] == T:
            u = u.T  # a column vector is one input
        if u.shape[1] != T:
            raise ValueError("u should have one column per sample of y.")
    if state_bounds is not None:
        state_bounds = np.asarray(state_bounds, dtype=float)
        if state_bounds.shape != (M, 2) or np.any(state_bounds[:, 0] > state_bounds[:, 1]):
            raise ValueError("state_bounds should be an M x 2 matrix of lower and upper bounds (lower <= upper).")

    # A linear model given by its matrices: constant Jacobians, additive noises
    linear_f, linear_h = not callable(f), not callable(h)
    if linear_f:
        A_lin = np.asarray(f, dtype=float).reshape(-1, M)
        if A_lin.shape != (M, M):
            raise ValueError("The matrix f should be M x M (M = the number of states in X0).")
    elif jac_f is None:
        raise ValueError("jac_f is required when f is a function.")
    if linear_h:
        C_lin = np.asarray(h, dtype=float).reshape(-1, M)
        if C_lin.shape != (N, M):
            raise ValueError("The matrix h should be N x M (N channels of y, M states in X0).")
    elif jac_h is None:
        raise ValueError("jac_h is required when h is a function.")

    def noise_cov(G, S, name):
        # Covariance of G w; a scalar covariance is that of independent noises of equal variance
        if S.shape[0] == 1:
            return S[0, 0] * (G @ G.T)
        if G.shape[1] != S.shape[0]:
            raise ValueError(f"The noise Jacobian has {G.shape[1]} columns but {name} is "
                             f"{S.shape[0]} x {S.shape[0]}.")
        return G @ S @ G.T

    def as_matrix(v, rows, name):
        v = np.asarray(v, dtype=float)
        if v.size % rows:
            raise ValueError(f"{name} should have {rows} rows.")
        return v.reshape(rows, -1)

    def clip(v):
        return v if state_bounds is None else np.clip(v, state_bounds[:, 0], state_bounds[:, 1])

    Xbar = np.zeros((M, T))
    Xhat = np.zeros((M, T))
    Pbar = np.zeros((M, M, T))
    Phat = np.zeros((M, M, T))
    As = np.zeros((M, M, T))
    innovations = np.full((N, T), np.nan)
    eye = np.eye(M)
    for k in range(T):
        uk = None if u is None else u[:, k]
        Xbar[:, k] = X
        Pbar[:, :, k] = P

        # Measurement update with the channels observed at this sample
        obs = np.isfinite(y[:, k])
        if obs.any():
            # Observation model linearized around the predicted state
            if linear_h:
                C, D, yp = C_lin, np.eye(N), C_lin @ X
            else:
                C, D = jac_h(X, uk, k)
                C, D = as_matrix(C, N, "The state Jacobian of h"), as_matrix(D, N, "The noise Jacobian of h")
                if C.shape[1] != M:
                    raise ValueError("The state Jacobian of h should be N x M.")
                yp = np.asarray(h(X, uk, k), dtype=float).ravel()
                if yp.size != N:
                    raise ValueError("h should return one value per channel of y.")
            innovations[obs, k] = y[obs, k] - yp[obs]
            Rk = noise_cov(D, R, "R")
            C, Rk, e = C[obs], Rk[np.ix_(obs, obs)], innovations[obs, k]

            # Kalman gain; alpha < 1 weights the new sample more than the past
            K = np.linalg.solve((C @ P @ C.T + alpha * Rk).T, C @ P.T).T
            X = clip(X + K @ e)

            # Joseph form of the corrected covariance, for the prior P / alpha
            IKC = eye - K @ C
            P = IKC @ P @ IKC.T / alpha + K @ Rk @ K.T
            P = (P + P.T) / 2  # symmetric against rounding

            # R follows the power of the recent innovations of the fully observed samples, each referred
            # to the noise v with the D of its own sample
            if gamma < 1 and obs.all():
                if D.shape[0] != D.shape[1]:
                    raise ValueError("The adaptation of R (gamma < 1) needs a square noise Jacobian of h.")
                recent.append(np.linalg.solve(D, e))
                S = np.mean([np.outer(z, z) for z in recent], axis=0)
                if R.shape[0] == 1 and N > 1:
                    R = R[0, 0] * np.eye(N)  # the scalar becomes a matrix once adapted
                R = gamma * R + (1 - gamma) * S
        Xhat[:, k] = X
        Phat[:, :, k] = P

        # Time update: state function linearized around the corrected state
        if linear_f:
            A, B, Xn = A_lin, eye, A_lin @ X
        else:
            A, B = jac_f(X, uk, k)
            A, B = as_matrix(A, M, "The state Jacobian of f"), as_matrix(B, M, "The noise Jacobian of f")
            if A.shape[1] != M:
                raise ValueError("The state Jacobian of f should be M x M.")
            Xn = np.asarray(f(X, uk, k), dtype=float).ravel()
            if Xn.size != M:
                raise ValueError("f should return one value per state.")
        As[:, :, k] = A
        X = clip(Xn)
        P = A @ P @ A.T + noise_cov(B, Q, "Q")
        P = (P + P.T) / 2

    # Backward pass: each estimate is corrected by the smoothed change of the next state
    Xsmooth = Xhat.copy()
    Psmooth = Phat.copy()
    for k in range(T - 2, -1, -1):
        G = Phat[:, :, k] @ As[:, :, k].T @ _sym_pinv(Pbar[:, :, k + 1])
        Xsmooth[:, k] = clip(Xhat[:, k] + G @ (Xsmooth[:, k + 1] - Xbar[:, k + 1]))
        Ps = Phat[:, :, k] + G @ (Psmooth[:, :, k + 1] - Pbar[:, :, k + 1]) @ G.T
        Psmooth[:, :, k] = (Ps + Ps.T) / 2
    return Xhat, Xsmooth, Phat, Psmooth, innovations
