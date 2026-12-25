"""
smoothness_prior_filter_kalman - Kalman filter, Kalman smoother and H-infinity filter of a signal
with a smoothness prior (a random walk of order 'order').

Revision History:
    2015: First release
    2026: Renamed from KalmanSmoothingPriorsFilter (briefly kalman_smoothness_priors_filter); the
        settings that were fixed in the code are inputs; default Q 1e-6 (was 2e-5); Python
        implementation
    2026: The adaptation window is a required input in samples (q_adapt_wlen, 7th argument; was
        the optional wlen, by default 100); order, Q, gamma and Qadapt accept None
    2026: Optional initial state X0 and covariance P0 (keyword arguments, also the start of the
        H-infinity filter). Default X0: the state of a constant signal equal to x[0] (was a ramp
        of slope x[0] per sample); default P0: 1e4 * signal power * identity (was 100*Q on the
        last state only, rank 1). This removes the start-up error and the divergence of an offset
        signal, the LinAlgError of a signal that starts with exact zeros, and the order > 2 limit
        of the smoother (the smoother is skipped with a warning only for a user P0 of rank below
        order - 1)
    2026: A warning when the given Q or R is zero
    2026: Help: the adapted R is biased upward by H P H'; the H-infinity pass starts from the R
        left by the Kalman pass (no code change)
    2026: y3 is the a posteriori H-infinity estimate H x(k|k), aligned with x (was the one-step
        prediction H x(k+1|k), one sample ahead); optional y3_mode, 'one-step-prediction' for the
        legacy output. KalmanSmoothingPriorsFilter keeps the legacy output.
    2026: Default Q = 1e-4*R, relative to the given R (was 1e-6, an absolute value, so the ratio
        Q/R depended on the units of x; equal for R = 0.01); optional defaults (keyword), 'legacy'
        for the former default.

Authors:
    Reza Sameni, 2015-2026

References:
    R. Sameni, Online filtering using piecewise smoothness priors: Application to normal and
    abnormal electrocardiogram denoising, Signal Processing, Volume 133, 2017, Pages 52-63,
    doi:10.1016/j.sigpro.2016.10.019.
    D. Simon, Optimal State Estimation: Kalman, H Infinity, and Nonlinear Approaches. Hoboken, NJ:
    Wiley, 2006.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import empty
from oset.generic.filters._kalman_common import rts_smoother, warn_zero_noise

P0_FACTOR = 1e4  # default P0 = P0_FACTOR * signal power * I (see the docstring)
# Default Q = R / Q_R_RATIO_INV (Q/R = 1e-4, the ratio of the help example, R = 0.01 with the former
# Q = 1e-6); R/1e4 (not 1e-4*R) gives exactly 1e-6 for R = 0.01
Q_R_RATIO_INV = 1e4


def smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, hinf=True, *, X0=None,
                                   P0=None, y3_mode=None, defaults=None):
    """Kalman filter/smoother and H-infinity filter with a smoothness prior.

    The signal is modeled as the output of 1/(1 - z^-1)^order driven by white noise of variance Q
    (a smoothness prior: its order-th finite difference is white; order 1 is a random walk, order
    2 a random walk of the slope), observed in white noise of variance R. The model is written in
    observer canonical form (state of dimension order, observation H = [1, 0, ..., 0], process
    noise on the last state component) and tracked by a Kalman filter (y1), a Rauch-Tung-Striebel
    smoother (y2) and an H-infinity filter (y3). The ratio Q/R sets the smoothness: a small Q/R
    gives a smoother output that follows fast changes of the signal less closely; the default
    Q = 1e-4*R fixes the ratio, so the filter does not depend on the units of x when R is given in
    them (R scales with x**2). Two optional
    adaptations follow nonstationary signals such as the ECG:

    - R (gamma < 1): at each sample R <- gamma*R + (1 - gamma)*m, with m the mean squared
      innovation over the last q_adapt_wlen samples;
    - Q (Qadapt): Q = Q0 * (local power / global power), the power of the last q_adapt_wlen + 1
      samples relative to the whole record, so the prior is looser (Q larger) where the signal is
      strong (e.g. on the QRS complexes) and tighter where it is weak; Q0 is the given Q.

    alpha monitors the whiteness of the innovations: the squared innovation divided by its
    predicted variance (H Pbar H' + R), averaged over the last q_adapt_wlen samples; it stays near
    1 when the model and the noise variances fit the data.

    Parameters
    ----------
    x : array_like
        Noisy signal (vector, any orientation; any units).
    R : float
        Initial observation noise variance (units of x**2).
    order : int or None
        Order of the smoothness prior (None for the default 2). Any order is smoothed with the
        default (full-rank) P0. With a P0 of rank below order - 1, the a priori covariance of the
        first samples is singular and the Kalman smoother cannot invert it: only the filters are
        computed (with a warning) and y2 and PSmoothed are NaN.
    Q : float or None
        Variance of the driving noise (units of x**2). None for the default 1e-4*R (relative to
        the given R, computed as R/1e4: Q/R = 1e-4, the ratio of the help example, R = 0.01 with
        the former default 1e-6); with defaults='legacy', 1e-6 (an absolute value: the ratio Q/R
        then depends on the units of x through R).
    gamma : float or None
        Adaptation rate of R, 0 < gamma <= 1 (1: fixed R; None for the default 0.9).
        The adapted R is the average of the squared innovations, whose expected value is
        H P H' + R (the prior part included), so it is biased upward by H P H'
        (arma_filter_kalman subtracts it).
        The H-infinity pass (y3) starts from the R left at the end of the Kalman pass (and its
        innovations window) and keeps adapting it with the innovations of the Kalman pass; Q is
        recomputed from the data at each sample before use when Qadapt is true (the given Q
        otherwise), so the Q left by the Kalman pass has no effect.
    Qadapt : bool or None
        Adapt Q to the power of the last q_adapt_wlen + 1 samples (None for the default True).
    q_adapt_wlen : int
        Window length (samples; required) of the adaptation of Q and R and of the innovation
        whiteness monitor alpha.
    hinf : bool, optional
        Also compute the H-infinity filter (the last four outputs; MATLAB: nargout >= 8).
        Default True.
    X0 : array_like or None, optional (keyword)
        Initial state (order elements; None for the default x[0]*cumsum(a[:order]), the state of a
        constant signal equal to x[0] in the observer form, where a are the coefficients of
        (1 - z^-1)^order). Also the initial state of the H-infinity filter.
    P0 : float or array_like or None, optional (keyword)
        Initial state covariance: a scalar (times the identity), an order x order matrix, or an
        order x order x 2 array whose second page is the initial matrix of the H-infinity filter
        (otherwise it starts from P0 too). None for the default
        P0_FACTOR*max(mean(x**2), eps)*eye(order), P0_FACTOR = 1e4: a diagonal, full-rank
        covariance whose standard deviation is 100 times the RMS of the signal, so the prior is
        uninformative relative to the signal (the common practice of starting a Kalman filter
        from a very large P0). It is scaled by the signal power so that it has the units of x**2;
        eps keeps it full rank for an all-zero signal.
    y3_mode : str or None, optional (keyword)
        Output y3 of the H-infinity filter (None for the default 'a-posteriori'):

        - 'a-posteriori': y3[k] = H x(k|k), the estimate of the signal at sample k from
          x[0..k], aligned with x, y1 and y2;
        - 'one-step-prediction': y3[k] = H x(k+1|k) = H A x(k|k), the prediction of the signal
          at sample k + 1 (the legacy output, one sample ahead of x).
    defaults : str or None, optional (keyword)
        Default of Q when it is not given (None for 'scale-invariant'): 'scale-invariant',
        Q = 1e-4*R (the initial R given); 'legacy', Q = 1e-6, the former default. A given Q is
        used as given with either value.

    A given Q or R of zero gives a UserWarning (not an error): Q = 0 trusts the model completely
    (the measurements are ignored) and R = 0 trusts the measurements completely (the model is
    ignored). The adapted Q and R may become zero internally without a warning.

    Returns
    -------
    y1 : ndarray
        Kalman filter output (causal), shape (N,), units of x.
    y2 : ndarray
        Kalman smoother output (non-causal), shape (N,), units of x.
    Pbar, Phat, PSmoothed : ndarray
        A priori, filter and smoother state covariance matrices (order x order x N; units of x^2).
    Kgain : ndarray
        Kalman gains (order x N; dimensionless).
    alpha : ndarray
        Normalized innovation power (whiteness monitor) averaged over the last q_adapt_wlen
        samples, shape (N,); dimensionless.
    y3 : ndarray
        H-infinity filter output (with hinf), shape (N,), units of x: the a posteriori estimate
        H x(k|k) by default, the one-step prediction H x(k+1|k) with
        y3_mode='one-step-prediction' (see Notes).
    PPhat : ndarray
        H-infinity filter matrices (order x order x N).
    KKgain : ndarray
        H-infinity filter gains (order x N).
    margin : ndarray
        Reserved (zeros, order x N).

    Notes
    -----
    H-infinity filter: the recursion of Simon (2006) with L = H, S = 1 and theta = 1:
    M = I - theta L' S L P + H' H P / R, K = P M^-1 H' / R,
    x(k|k) = x(k|k-1) + K (x[k] - H x(k|k-1)), x(k+1|k) = A x(k|k), P <- A P M^-1 A' + B Q B'.
    The recursion propagates the prediction x(k+1|k); x(k|k) is the a posteriori estimate it is
    propagated from (with the same gain K), so y3 = H x(k|k) is aligned with x. (The worst-case
    bound of Simon (2006) is derived for the prediction; x(k|k) is its measurement update with
    the same gain.) In a check (3 and
    7 Hz sines in white noise, fs = 200 Hz, order 2, fixed Q and R) the prediction was 0.98 and
    0.89 sample ahead of the a posteriori estimate at 3 and 7 Hz, whose phase delay matched that
    of y1 to 0.03 sample. It bounds the worst-case estimation error instead of minimizing its variance, so it is less sensitive to
    model mismatch than the Kalman filter.

    For a stable filter the effect of X0 and P0 vanishes over time, so a large P0 mainly lets the
    first samples set the state. The factor 1e4 is not critical: in a test (sine plus white noise,
    orders 2-3) the RMS errors of the Kalman filter and smoother agreed to 2-3 digits for factors
    1e2 to 1e10, and the Kalman filter of the first 12 samples (Joseph-form covariance update)
    matched an exact rational computation to 2e-14 for factors up to 1e12, so a large P0 causes no
    cancellation. The H-infinity filter at order 4 can still diverge (10 of 80 test runs; 42 of 80
    with the legacy start [x[0], 0], 100 B Q B'), independently of the factor.

    Default Q: on a PTB sample ECG (leads I-III, 25 s, 1 kHz, mV, white noise of std 0.05 mV
    added, R = 0.01, 0.5 s window) the smoother error against the clean lead was 21, 41, 38 % with
    Q = 1e-4*R (the same as the legacy Q = 1e-6 at this R) and 57, 71, 68 % with Q = 1e-6*var(x)
    (noisy input: 42, 20, 29 %). With the same leads in uV (x times 1e3, R times 1e6)
    Q = 1e-4*R gives the same errors and the legacy Q = 1e-6 84-99 %. Q relative to R keeps the
    ratio when x and R change units; 1e-6*var(x) would not, since R is a given input.

    Examples
    --------
    ECG denoising (fs in Hz) with the default order, Q, gamma and Qadapt and a 0.5 s adaptation
    window:

    >>> y2 = smoothness_prior_filter_kalman(ecg, 0.01, None, None, None, None,
    ...                                     round(0.5 * fs))[1]  # doctest: +SKIP
    """
    if q_adapt_wlen is None or np.size(q_adapt_wlen) == 0:
        raise ValueError("q_adapt_wlen (the adaptation window length, in samples) is required")
    warn_zero_noise("smoothness_prior_filter_kalman", "Q", Q, "Q")
    warn_zero_noise("smoothness_prior_filter_kalman", "R", R, "R")
    x = np.asarray(x, dtype=float).ravel()
    order = 2 if empty(order) else int(order)
    defaults = "scale-invariant" if empty(defaults) or defaults == "" else defaults
    if not (isinstance(defaults, str) and defaults.lower() in ("scale-invariant", "legacy")):
        raise ValueError("defaults must be 'scale-invariant' or 'legacy'")
    if not empty(Q):
        Q = float(Q)
    elif defaults.lower() == "legacy":
        Q = 1e-6  # legacy default (absolute, units of x**2)
    else:
        Q = float(R) / Q_R_RATIO_INV  # Q relative to the given R (Q/R = 1e-4)
    gamma = 0.9 if empty(gamma) else float(gamma)
    Qadapt = True if empty(Qadapt) else bool(Qadapt)
    y3_mode = "a-posteriori" if empty(y3_mode) or y3_mode == "" else str(y3_mode).lower()
    if y3_mode not in ("a-posteriori", "one-step-prediction"):
        raise ValueError("y3_mode must be 'a-posteriori' or 'one-step-prediction'")
    wlen = int(q_adapt_wlen)
    R = float(R)
    # Observer canonical form of 1/(1 - z^-1)^order: a holds the coefficients of (1 - z^-1)^order,
    # the driving noise enters the last state component and the output is the first one
    a = np.diff(np.concatenate([np.zeros(order), [1.0], np.zeros(order)]), order)
    B = np.concatenate([np.zeros(len(a) - 2), [1.0]])
    order = len(a) - 1
    A = np.hstack([-a[1:, None], np.vstack([np.eye(order - 1), np.zeros((1, order - 1))])])
    H = np.concatenate([[1.0], np.zeros(order - 1)])
    n = len(x)
    BB = np.outer(B, B)
    # Initial state: by default the state of a constant signal equal to x[0]
    if empty(X0):
        X0 = x[0] * np.cumsum(a[:order])
    else:
        X0 = np.asarray(X0, dtype=float).ravel()
        if X0.size != order:
            raise ValueError(f"X0 must have order ({order}) elements")
    # Initial covariance: by default uninformative relative to the signal (P0_FACTOR times its
    # power, floored at eps for an all-zero signal)
    if empty(P0):
        P0 = P0_FACTOR * max(np.mean(x ** 2), np.finfo(float).eps) * np.eye(order)
    else:
        P0 = np.asarray(P0, dtype=float)
        if P0.size == 1:
            P0 = float(P0.ravel()[0]) * np.eye(order)
        elif not (P0.shape[:2] == (order, order) and P0.ndim <= 3
                  and (P0.ndim == 2 or P0.shape[2] in (1, 2))):
            raise ValueError(f"P0 must be a scalar, an order x order ({order} x {order}) matrix "
                             "or an order x order x 2 array")
    PP0 = P0 if P0.ndim == 2 else P0[:, :, -1]  # H-infinity filter (second page, if any)
    P0 = P0 if P0.ndim == 2 else P0[:, :, 0]
    # Each time update adds at most one rank (B Q B'), so a P0 of rank below order - 1 leaves the
    # first a priori covariances singular and the smoother, which inverts them, impossible
    rank_p0 = np.linalg.matrix_rank(P0)
    smooth = rank_p0 + 1 >= order
    if not smooth:
        warnings.warn(f"P0 has rank {rank_p0} < order - 1 = {order - 1}: the a priori covariance "
                      "of the first samples is singular, so the smoother outputs y2 and "
                      "PSmoothed are NaN", stacklevel=2)
    Xminus = X0.copy()
    Pminus = P0.copy()
    alpha = np.ones(n)
    mem1 = np.ones(wlen)  # recent normalized squared innovations (whiteness monitor)
    mem2 = np.zeros(wlen) + R  # recent squared innovations, initialized at R
    Xhat = np.zeros((order, n))
    Xbar = np.zeros((order, n))
    Phat = np.zeros((order, order, n))
    Pbar = np.zeros((order, order, n))
    Kgain = np.zeros((order, n))
    innovations = np.zeros(n)
    Q0 = Q
    norm_x = np.linalg.norm(x)
    eye = np.eye(order)

    def adapt_q(k):
        """Q0 times the power of the last wlen + 1 samples relative to that of the whole record."""
        idx = x[max(k - wlen, 0):k + 1]
        return Q0 * (np.sqrt(n / len(idx)) * np.linalg.norm(idx) / norm_x) ** 2

    # Forward filtering: measurement update, noise adaptation, time update
    for k in range(n):
        Xbar[:, k] = Xminus
        Pbar[:, :, k] = Pminus
        M = float(H @ Pminus @ H) + R
        K = Pminus @ H / M
        IKH = eye - np.outer(K, H)
        Pplus = IKH @ Pminus @ IKH.T + np.outer(K, K) * R  # Joseph form
        innovations[k] = x[k] - float(H @ Xminus)
        Xplus = Xminus + K * innovations[k]
        if gamma < 1:
            mem2 = np.concatenate([[innovations[k] ** 2], mem2[:-1]])
            R = gamma * R + (1 - gamma) * np.mean(mem2)
        if Qadapt:
            Q = adapt_q(k)
        mem1 = np.concatenate([[innovations[k] ** 2 / M], mem1[:-1]])
        alpha[k] = np.mean(mem1)
        Xminus = A @ Xplus
        Pminus = A @ Pplus @ A.T + Q * BB
        Xhat[:, k] = Xplus
        Phat[:, :, k] = Pplus
        Kgain[:, k] = K
    # Backward smoothing (Rauch-Tung-Striebel); NaN when the a priori covariances are singular
    if smooth:
        X, PS = rts_smoother(A, Xhat, Phat, Xbar, Pbar)
    else:
        X, PS = np.full_like(Xhat, np.nan), np.full_like(Phat, np.nan)
    y1, y2 = H @ Xhat, H @ X
    if not hinf:
        return y1, y2, Pbar, Phat, PS, Kgain, alpha

    # H-infinity filter (Simon, 2006) with L = H, S = 1, theta = 1; it continues the R and Q
    # adaptation of the Kalman filter. XX is the one-step prediction x(k+1|k) and XXpost the a
    # posteriori estimate x(k|k).
    XXhat = np.zeros((order, n))
    PPhat = np.zeros((order, order, n))
    KKgain = np.zeros((order, n))
    Sbar = np.outer(H, H)
    XX = X0.copy()
    P = PP0.copy()
    margin = np.zeros((order, n))
    HtH = np.outer(H, H)
    for k in range(n):
        if gamma < 1:
            mem2 = np.concatenate([[innovations[k] ** 2], mem2[:-1]])
            R = gamma * R + (1 - gamma) * np.mean(mem2)
        if Qadapt:
            Q = adapt_q(k)
        # Gain and Riccati-like update of the H-infinity filter
        M = eye - Sbar @ P + HtH @ P / R
        PM = np.linalg.solve(M.T, P.T).T  # P / M
        K = PM @ H / R
        innov = x[k] - float(H @ XX)
        XXpost = XX + K * innov  # a posteriori estimate x(k|k)
        XX = A @ XX + A @ K * innov  # prediction x(k+1|k) = A x(k|k), in the legacy form (same rounding)
        P = A @ PM @ A.T + Q * BB
        XXhat[:, k] = XX if y3_mode == "one-step-prediction" else XXpost
        PPhat[:, :, k] = P
        KKgain[:, k] = K
    return y1, y2, Pbar, Phat, PS, Kgain, alpha, H @ XXhat, PPhat, KKgain, margin
