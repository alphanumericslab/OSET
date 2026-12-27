"""
tf_filter_kalman - Kalman filter and smoother of a signal modeled as the output of a transfer
function driven by white noise.

Revision History:
    2008: First release.
    2026: Python port; renamed from KalmanSmoother (snake_case; the MATLAB KalmanSmoother remains
        as a deprecated wrapper). A scalar R is used for every sample.
    2026: gamma and the window implemented (they were unused): R adaptation and the innovation
        whiteness monitor (new output alpha) of ecg_den_ekf_smoother. Numerators longer than a
        scalar are padded to the state dimension (the padding assumed a scalar b).
    2026: The window of the innovation monitor and R adaptation is a required input in samples
        (innov_wlen, 7th argument; was the optional VarWinlen, by default
        max(1, round(len(x)/10))); Q, R and gamma accept None.
    2026: The outputs are the estimate of the modeled signal in every realization (were the
        first state, one sample ahead or late in the controller form).
    2026: Optional initial state X0 and covariance P0; a warning when the given Q or R is zero.
        Default P0 = 1e4*max(mean(x**2), eps)*eye(L)/(H H'), independent of Q (was
        2*Q*diag([1, 0.01, ...]), zero with Q = 0); default X0 = pinv(H) x[0], whose output is
        x[0] in the controller form too (was [x[0], 0, ...]).
    2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty
from oset.generic.filters._kalman_common import (
    P0_FACTOR,
    rts_smoother,
    signal_power,
    var,
    warn_zero_noise,
)


def tf_filter_kalman(x, b, a, Q, R, gamma, innov_wlen, mode=None, X0=None, P0=None):
    """Kalman filter and smoother of a signal modeled as the output of a transfer function driven
    by white noise.

    The signal s(n) is modeled as the output of the strictly proper transfer function b(z)/a(z)
    driven by white noise of variance Q, and is observed in white noise of variance R,
    x(n) = s(n) + v(n). The model is put in state-space form with L = len(a) - 1 states, in the
    observer or the controller canonical form (Kailath, 1980)::

        state(n+1) = A state(n) + B w(n),    x(n) = H state(n) + v(n)

    A Kalman filter (Joseph-form covariance update) runs forward and a Rauch-Tung-Striebel
    smoother backward; the outputs are the estimates H state(n) of s(n). For nonstationary noise,
    R can track the innovations (gamma < 1), as in ecg_den_ekf_smoother, and the whiteness of the
    innovations is monitored by ``alpha``. Typical uses are the denoising of a biosignal (e.g.
    EEG) whose spectrum is described by an AR or ARMA model.

    Parameters
    ----------
    x : array_like
        Noisy signal (vector, any orientation, N samples; any amplitude unit).
    b, a : array_like
        Numerator and denominator of the model transfer function (len(b) < len(a)); both are
        normalized by a[0].
    Q : float or None
        Variance of the driving noise (units of x^2; None for the default var(x)).
    R : float, array_like or None
        Observation noise variance (units of x^2), a scalar or one value per sample (None for the
        default var(x)).
    gamma : float or None
        Forgetting factor of the observation noise variance, 0 < gamma <= 1 (1: fixed R). With
        gamma < 1, R (then a scalar) is updated after each sample as
        gamma*R + (1 - gamma)*(mean squared innovation over the last innov_wlen samples).
        None for the default 1. The adapted R is the average of the squared innovations, whose
        expected value is H P H' + R (the prior part included), so it is biased upward by H P H'
        (arma_filter_kalman subtracts it).
    innov_wlen : int
        Window length (samples; required) of the innovation whiteness monitor alpha and of the R
        adaptation.
    mode : {'obsvr', 'contr'}, optional
        Observer (default) or controller canonical form; any other value selects the observer
        form.
    X0 : array_like, optional
        Initial state (L elements, L = len(a) - 1). Default (None): the minimum-norm state whose
        output is the first sample, H X0 = x[0], i.e. pinv(H) x[0]: [x[0], 0, ..., 0] in the
        observer form and b x[0] / (b'b) (b padded to L taps) in the controller form.
    P0 : float or array_like, optional
        Initial state covariance: a scalar (times the identity) or an L x L matrix. Default
        (None): 1e4*max(mean(x**2), eps)*eye(L) in the observer form (states in the units of x)
        and that divided by b'b in the controller form (states in the units of the input u of
        b(z), s = b' [u(n-1), ...]), so that H P0 H' is 1e4 times the power of x in both forms: a
        prior standard deviation of the output 100 times the RMS of x, uninformative relative to
        the signal (as in smoothness_prior_filter_kalman). It does not depend on Q, so with Q = 0
        the filter still adapts and the smoother is not singular; eps keeps it positive for an
        all-zero x.

    Returns
    -------
    y1, y2 : ndarray
        Kalman filter and Kalman smoother outputs (N,; units of x): the estimates of the modeled signal s(n)
        (the output of the transfer function) from the samples up to n and from all the
        samples. In both forms s(n) = H state(n), the state combination of the observation
        model: the first state in the observer form, and b' state(n) (b padded to L taps) in the
        controller form.
    Pbar, Phat, PSmoothed : ndarray
        A priori, filter and smoother state covariance matrices (L x L x N), in the squared units of
        the states, as P0 (units of x^2 in the observer form).
    Kgain : ndarray
        Kalman gains (L x N).
    innovations : ndarray
        Innovation signal x(n) - H state_prior(n) (N,; units of x).
    alpha : ndarray
        Innovation whiteness monitor: the squared innovation normalized by its predicted
        variance, averaged over the last innov_wlen samples (N,; dimensionless, close to 1 when the model and R
        fit the data).

    Notes
    -----
    A given Q or R of zero (all entries) gives a UserWarning (not an error): with Q = 0 the states
    evolve deterministically and the measurements only correct the initial uncertainty P0 (the
    gain tends to zero, unless the model is unstable); with R = 0 the measurements are taken as
    exact. NaN samples are not supported (they propagate to all outputs); arma_filter_kalman
    treats them as missing.

    References
    ----------
    T. Kailath, Linear Systems, Prentice-Hall, 1980 (canonical state-space realizations).

    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965, doi:10.2514/3.3166.

    Examples
    --------
    Smooth an AR(2) process in white noise (defaults for Q, R and gamma; a 0.5 s window at the
    sampling frequency fs):

    >>> y2 = tf_filter_kalman(x, 1, [1, -1.6, 0.8], None, None, None, round(0.5 * fs))[1]  # doctest: +SKIP
    """
    # Input arguments (innov_wlen is required; the zero-noise warnings precede the defaults)
    if innov_wlen is None or np.size(innov_wlen) == 0:
        raise ValueError("innov_wlen (the innovation monitoring window length, in samples) is required")
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    warn_zero_noise("tf_filter_kalman", "Q", Q, "Q")
    warn_zero_noise("tf_filter_kalman", "R", R, "R")
    Q = var(x) if empty(Q) else float(Q)
    R = var(x) if empty(R) else R
    gamma = 1.0 if empty(gamma) else float(gamma)
    VarWinlen = int(innov_wlen)
    if gamma < 1 and np.size(R) > 1:
        raise ValueError("R must be a scalar when it adapts (gamma < 1)")
    R = np.full(n, float(R)) if np.ndim(R) == 0 or np.size(R) == 1 else np.asarray(R, dtype=float).ravel()
    mode = "obsvr" if empty(mode) else mode
    b = np.atleast_1d(np.asarray(b, dtype=float)).ravel()
    a = np.atleast_1d(np.asarray(a, dtype=float)).ravel()
    if len(b) >= len(a):
        raise ValueError("model is not strictly proper")
    # State-space model: coefficients normalized by a[0]
    b = b / a[0]
    a = a / a[0]
    L = len(a) - 1
    b = np.concatenate([np.zeros(L - len(b)), b])  # numerator delayed to the state dimension (strictly proper model)
    if mode == "contr":  # controller form: states u(n-1), ..., u(n-L) with u = w/a(z)
        A = np.vstack([-a[1:], np.hstack([np.eye(L - 1), np.zeros((L - 1, 1))])])
        B = np.concatenate([[1.0], np.zeros(L - 1)])
        H = b.copy()
    else:  # observer form: the first state is the signal
        A = np.hstack([-a[1:, None], np.vstack([np.eye(L - 1), np.zeros((1, L - 1))])])
        B = b.copy()
        H = np.concatenate([[1.0], np.zeros(L - 1)])
    if empty(X0):
        # Default X0: the minimum-norm state whose output is the first sample, pinv(H) x[0]
        Xminus = H * (x[0] / float(H @ H))
    else:
        Xminus = np.asarray(X0, dtype=float).ravel().copy()
        if Xminus.size != L:
            raise ValueError("X0 should be a vector of length L = len(a) - 1")
    if empty(P0):
        # Default P0: P0_FACTOR times the power of x per state, in the units of the state (those of
        # x in the observer form; those of the input u of b(z) in the controller form,
        # s = b' [u(n-1), ...], about the power of x over b'b): H P0 H' = P0_FACTOR * power(x) in
        # both forms; independent of Q
        Pminus = P0_FACTOR * signal_power(x) / float(H @ H) * np.eye(L)
    elif np.size(P0) == 1:
        Pminus = float(np.ravel(P0)[0]) * np.eye(L)
    else:
        Pminus = np.asarray(P0, dtype=float).copy()
        if Pminus.shape != (L, L):
            raise ValueError("P0 should be a scalar or an L x L matrix (L = len(a) - 1)")
    Xhat = np.zeros((L, n))
    Xbar = np.zeros((L, n))
    Phat = np.zeros((L, L, n))
    Pbar = np.zeros((L, L, n))
    Kgain = np.zeros((L, n))
    innovations = np.zeros(n)
    alpha = np.zeros(n)
    mem1 = np.ones(VarWinlen)  # normalized squared innovations (whiteness monitor)
    mem2 = np.full(VarWinlen, R[0])  # squared innovations (R adaptation)
    eye = np.eye(L)
    BQB = Q * np.outer(B, B)
    # Forward Kalman filtering
    for k in range(n):
        Xbar[:, k] = Xminus
        Pbar[:, :, k] = Pminus
        M = float(H @ Pminus @ H) + R[k]  # predicted innovation variance
        K = Pminus @ H / M
        IKH = eye - np.outer(K, H)
        Pplus = IKH @ Pminus @ IKH.T + np.outer(K, K) * R[k]  # Joseph form
        innovations[k] = x[k] - float(H @ Xminus)
        # Whiteness monitor: mean normalized squared innovation over the window (about 1 if
        # consistent)
        mem1 = np.concatenate([[innovations[k] ** 2 / M], mem1[:-1]])
        alpha[k] = mem1.mean()
        if gamma < 1 and k < n - 1:  # R for the next sample: exponential average of the mean squared innovation
            mem2 = np.concatenate([[innovations[k] ** 2], mem2[:-1]])
            R[k + 1] = gamma * R[k] + (1 - gamma) * mem2.mean()
        Xplus = Xminus + K * innovations[k]
        Xminus = A @ Xplus
        Pminus = A @ Pplus @ A.T + BQB
        Xhat[:, k] = Xplus
        Phat[:, :, k] = Pplus
        Kgain[:, k] = K
    X, PS = rts_smoother(A, Xhat, Phat, Xbar, Pbar)  # backward Rauch-Tung-Striebel smoothing
    # Outputs: the modeled signal s(n) = H state(n) of the observation model
    # x(n) = H state(n) + v(n). Observer form: H = [1, 0, ..., 0], s(n) is the first state.
    # Controller form: the state is [u(n-1), ..., u(n-L)] with u = w/a(z), so the first state is
    # u(n-1), and s(n) = H state(n) = sum_i b_i u(n-i) (b padded to L taps) combines all the
    # states; for b = 1 (padded [0, ..., 0, 1]) s(n) = u(n-L), the last state, while the first
    # state is s(n + L - 1).
    return H @ Xhat, H @ X, Pbar, Phat, PS, Kgain, innovations, alpha
