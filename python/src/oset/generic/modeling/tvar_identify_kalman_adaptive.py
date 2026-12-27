"""
tvar_identify_kalman_adaptive - Kalman filter and smoother identification of a
time-varying autoregressive (TV-AR) model.

Revision History:
    2008: First release
    2023: Released as tvar_kalman_sys_identify, adapted from arma_kalman_filter (the TV-ARMA
        Kalman filter renamed in 2023 from KalmanARFilter; now arma_filter_kalman) to identify
        TV-AR coefficients. (The original line "Renamed from deprecated version KalmanARFilter()"
        was inaccurate; corrected 2026-12-21.)
    2026: Python port; fixes shared with MATLAB: argument order of predict_forward,
        Q * eye(L) process noise (a scalar Q was added to every covariance entry), zero initial
        coefficients, NaN samples skipped
    2026: Renamed from tvar_kalman_sys_identify (purpose-based names; the MATLAB name
        tvar_kalman_sys_identify remains as a deprecated wrapper), then from tvar_kalman_adaptive
        to tvar_identify_kalman_adaptive, for coherence with the other
        identification tools (no alias for tvar_kalman_adaptive)
    2026: The innovations monitor window is a required input in samples (innov_wlen, 6th argument;
        was the optional wlen, by default round(0.1 * len(y))); Q, R and gamma accept None
    2026: Optional initial values X0 and P0; the default P0 is a large multiple of the identity,
        independent of Q (it was 1e8 * Q, so with Q = 0 the gain was zero and the coefficients
        never moved); Q is required (its default var(y) carried the signal's units squared,
        whereas the coefficients have no units)
    2026: A warning when the given Q or R is zero; Q = 0 (recursive least squares) stays
        supported and its zero-Q warning is expected
    2026: A one-element array Q or P0 is a scalar, as in MATLAB (it was rejected as not L x L)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.
    2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2020-2026

References:
    H. E. Rauch, F. Tung and C. T. Striebel (1965). Maximum likelihood estimates of linear
    dynamic systems. AIAA Journal, 3(8), 1445-1450, doi:10.2514/3.3166.
    S. Haykin (2002). Adaptive Filter Theory, 4th ed., Prentice Hall.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from math import comb

import numpy as np

from oset._compat import var
from oset.generic.filters._kalman_common import warn_zero_noise


def tvar_identify_kalman_adaptive(y, L, Q, R, gamma, innov_wlen, mode=None, predict_forward=None, X0=None,
                         P0=None):
    """Time-varying AR (TV-AR) model identification by a Kalman filter and smoother.

    The AR coefficients follow independent random walks, a(n+1) = a(n) + w(n) with cov(w) = Q, and
    each sample is observed through y(n) = -[y(n-1), ..., y(n-L)] a(n) + v(n), var(v) = R
    (MATLAB's AR convention, A(z) = 1 + a_1 z^-1 + ... + a_L z^-L). The forward filter tracks the
    coefficients causally and the Rauch-Tung-Striebel smoother uses the whole record. The
    observation noise variance can adapt to nonstationary signals: the innovations power is
    averaged over the last ``innov_wlen`` samples and R is updated as
    R <- gamma R + (1 - gamma) (innovations power); its ratio eta to R monitors the consistency
    of the filter (about 1 when the model fits). Samples that are NaN, or whose regressor
    contains NaN, are skipped (no measurement update). Typical uses: tracking the spectral
    content of nonstationary biosignals (EEG, HRV, ECG noise) through their TV-AR coefficients.

    Parameters
    ----------
    y : array_like
        Signal (vector of length T, any orientation; NaN for missing samples; any amplitude unit).
    L : int
        AR model order.
    Q : float or array_like
        Process noise covariance of the coefficient random walks: a scalar (Q * eye(L)) or an
        L x L matrix (required). The coefficients have no units, so Q is chosen by the caller,
        for example from the expected change of the coefficients per sample (Q = 0: a constant
        AR model, fitted by recursive least squares; it gives the zero-Q warning below).
    R : float or None
        Observation noise variance (the variance of the AR innovations; units of y^2; None for the
        default var(y)).
    gamma : float or None
        Noise variance adaptation factor (1: no adaptation; None for the default 1).
    innov_wlen : int
        Window length of the innovations power monitor and of the adaptation of R (samples;
        required).
    mode : unused
        Kept for argument-order compatibility with the MATLAB version.
    predict_forward : int, optional
        Forward prediction steps. Default 1.
    X0 : array_like, optional
        Initial AR coefficients (length L, without the leading 1). Default (None): zeros.
    P0 : float or array_like, optional
        Initial covariance of the coefficients: a scalar (P0 * eye(L)) or an L x L matrix.
        Default (None): 1e4 * max_k comb(L, k)**2 * eye(L). The coefficients of a stable AR(L)
        polynomial satisfy |a_k| <= comb(L, k), so the default prior standard deviation is 100
        times the largest coefficient of any stable model: uninformative, and independent of Q
        and of the signal's scale.

    A given Q (all entries) or R of zero gives a UserWarning (not an error): with Q = 0 the states
    evolve deterministically and the measurements only correct the initial uncertainty P0 (the
    gain tends to zero, unless the model is unstable); with R = 0 the measurements are taken as
    exact. The adapted R may become zero internally without a warning. Q = 0 given on purpose is
    the supported recursive-least-squares mode (a constant AR model, see Q): there the zero-Q
    warning is expected, a reminder that the coefficients cannot track changes; silence it with
    ``warnings.filterwarnings("ignore", "tvar_identify_kalman_adaptive: Q")``.

    Returns
    -------
    a_kf_prior, a_kf_post, a_ks : ndarray
        A priori (one-step-ahead predicted), filtered and smoothed AR coefficients (L x T).
    P_kf_prior, P_kf_post, P_ks : ndarray
        Corresponding error covariances (L x L x T).
    kf_gain : ndarray
        Kalman gains (L x T; zero for skipped samples).
    eta : ndarray
        Running innovations power normalized by R (length T; dimensionless; about 1 when the filter is
        consistent, NaN for skipped samples).
    a_kf_pred, P_kf_pred : ndarray
        predict_forward-step-ahead predicted coefficients and covariances (L x T, L x L x T);
        column n is the prediction made after sample n - 1 (X0, P0 at n = 0). With the
        random-walk model the predicted coefficients equal a_kf_prior and only the covariance
        grows with predict_forward.
    innovations : ndarray
        Innovations y(n) - y_prior(n) (length T; units of y; NaN for skipped samples).

    Raises
    ------
    ValueError
        For a missing Q or innov_wlen, or a Q, X0 or P0 of the wrong size.

    Examples
    --------
    Coefficient changes of about 0.01 per sample (Q = 0.01**2), defaults for R and gamma, a
    0.5 s innovations window at the sampling frequency fs::

        a_ks = tvar_identify_kalman_adaptive(y, 2, 1e-4, None, None, round(0.5 * fs))[2]
    """
    # Input checks and defaults (random-walk model of the coefficients).
    if innov_wlen is None or np.size(innov_wlen) == 0:
        raise ValueError("innov_wlen (the innovations monitoring window length, in samples) is required")
    y = np.asarray(y, dtype=float).ravel()
    T = len(y)
    if Q is None or np.size(Q) == 0:
        raise ValueError("Q (the process noise covariance of the AR coefficients) is required: the "
                         "coefficients have no units, so choose it from their expected change per "
                         "sample (Q = 0 for a constant AR model)")
    warn_zero_noise("tvar_identify_kalman_adaptive", "Q", Q, "Q")
    warn_zero_noise("tvar_identify_kalman_adaptive", "R", R, "R")
    finite = y[~np.isnan(y)]
    R = var(finite) if R is None else R
    Q = float(np.ravel(Q)[0]) * np.eye(L) if np.size(Q) == 1 else np.asarray(Q, dtype=float)
    if Q.shape != (L, L):
        raise ValueError("Q should be a scalar or an L x L matrix")
    if X0 is None or np.size(X0) == 0:
        X0 = np.zeros(L)
    X0 = np.asarray(X0, dtype=float).ravel()
    if X0.size != L:
        raise ValueError("X0 should be a vector of length L")
    if P0 is None or np.size(P0) == 0:
        # |a_k| <= comb(L, k) for a stable AR(L) polynomial: a prior standard deviation of 100
        # times the largest attainable coefficient is uninformative
        P0 = 1e4 * max(comb(L, k) for k in range(1, L + 1)) ** 2
    P0 = float(np.ravel(P0)[0]) * np.eye(L) if np.size(P0) == 1 else np.asarray(P0, dtype=float)
    if P0.shape != (L, L):
        raise ValueError("P0 should be a scalar or an L x L matrix")
    gamma = 1 if gamma is None else gamma
    wlen = int(innov_wlen)
    predict_forward = 1 if predict_forward is None else predict_forward
    # Initial state, innovations power monitor (initialized at R) and storage.
    I = np.eye(L)
    x_prior = X0.copy()
    P_prior = P0.copy()
    x_pred, P_pred = x_prior.copy(), P_prior.copy()
    run_pow = np.zeros(wlen) + R
    innov = np.zeros(T)
    X_pred, X_post, X_prior = np.zeros((L, T)), np.zeros((L, T)), np.zeros((L, T))
    P_kf_pred, P_kf_post, P_kf_prior = (np.zeros((L, L, T)) for _ in range(3))
    kf_gain = np.zeros((L, T))
    eta = np.zeros(T)
    # Forward filtering stage.
    for n in range(T):
        # Regressor of the past L samples (zero-padded at the start).
        past = -y[max(n - L, 0):n][::-1]
        H = np.concatenate([past, np.zeros(L - len(past))])
        X_prior[:, n], P_kf_prior[:, :, n] = x_prior, P_prior
        X_pred[:, n], P_kf_pred[:, :, n] = x_pred, P_pred
        if not np.isnan(y[n]) and not np.any(np.isnan(H)):
            K = P_prior @ H / (H @ P_prior @ H + R)
            IKH = I - np.outer(K, H)
            P_post = IKH @ P_prior @ IKH.T + np.outer(K, K) * R
            innov[n] = y[n] - H @ x_prior
            x_post = x_prior + K * innov[n]
            # Running innovations power over the last innov_wlen samples; R follows it with the
            # adaptation factor gamma (nonstationary signals).
            run_pow = np.concatenate([[innov[n] ** 2], run_pow[:-1]])
            v = np.mean(run_pow)
            eta[n] = v / R
            R = gamma * R + (1 - gamma) * v
        else:  # missing sample: no measurement update
            K, P_post, x_post = np.zeros(L), P_prior, x_prior
            innov[n], eta[n] = np.nan, np.nan
        X_post[:, n], P_kf_post[:, :, n], kf_gain[:, n] = x_post, P_post, K
        x_prior = x_post
        P_prior = P_post + Q  # A = I (random-walk coefficients)
        # predict_forward-step-ahead prediction (A = I: only the covariance grows).
        x_pred, P_pred = x_prior, P_prior
        for _ in range(int(predict_forward) - 1):
            P_pred = P_pred + Q
    # Backward smoothing stage (Rauch-Tung-Striebel).
    P_ks = np.zeros_like(P_kf_post)
    P_ks[:, :, -1] = P_kf_post[:, :, -1]
    X_s = np.zeros_like(X_post)
    X_s[:, -1] = X_post[:, -1]
    for n in range(T - 2, -1, -1):
        S = np.linalg.solve(P_kf_prior[:, :, n + 1].T, P_kf_post[:, :, n].T).T
        X_s[:, n] = X_post[:, n] + S @ (X_s[:, n + 1] - X_prior[:, n + 1])
        P_ks[:, :, n] = P_kf_post[:, :, n] - S @ (P_kf_prior[:, :, n + 1] - P_ks[:, :, n + 1]) @ S.T
    return (X_prior, X_post, X_s, P_kf_prior, P_kf_post, P_ks, kf_gain, eta, X_pred, P_kf_pred,
            innov)
