"""
arma_filter_kalman - Kalman filter and smoother of a signal with an ARMA model observed in white noise.

Revision History:
    2008: First release.
    2023: Renamed from deprecated version KalmanARFilter().
    2024: Updated help.
    2026: Python port; renamed from arma_kalman_filter (purpose-based names; the MATLAB name
        arma_kalman_filter remains as a deprecated wrapper). Numerators longer than a scalar are
        padded to the state dimension; help corrected and completed.
    2026: The innovations monitoring window is a required input in samples (innov_wlen, 7th
        argument; was the optional wlen, by default ceil(0.01 * len(y))); q, r and gamma accept
        None.
    2026: The signal outputs are the estimate of the modeled signal in every realization (were the
        first state, one sample ahead or late outside the observer form).
    2026: Optional initial state X0 and covariance P0; a warning when the given q or r is zero.
        Default P0 = 1e4*max(mean(y**2), eps)*eye(L) (divided by b'b in the controller form),
        independent of q (was diag([1e2*q, q, ...]), zero with q = 0); default X0 =
        pinv(H) median(y), whose output is median(y) in every form (was [median(y), 0, ...]).
    2026: The adaptation of a scalar r (gamma != 1) is recursive, r[n+1] = gamma*r[n] + ...; it
        blended the given r[n+1]. A vector r keeps the per-sample blend. New input legacy runs the
        previous adaptation.
    2026: The default q and r omit the NaN samples (var(y) was NaN for a y with missing samples,
        so every output was NaN).
    2026: An innov_wlen longer than y is capped at the length of y (MATLAB stopped with an index
        error).
    2026 (v5.1.1): Help and warning text of a zero q or r corrected: with q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import var
from oset.generic.filters._kalman_common import P0_FACTOR, signal_power, warn_zero_noise


def _mrdivide(A, B):
    """Right matrix division A / B (MATLAB mrdivide), i.e. A @ inv(B) by a linear solve."""
    return np.linalg.solve(B.T, A.T).T


def arma_filter_kalman(y, b, a, q, r, gamma, innov_wlen, mode=None, predict_forward=None, X0=None,
                       P0=None, legacy=False):
    """Kalman filter and smoother of a signal with an ARMA model observed in white noise.

    The signal s(n) is modeled as the output of the rational filter B(z)/A(z) driven by white
    noise w(n) of variance q, and is observed as y(n) = s(n) + v(n), with white observation noise
    v(n) of variance r. The transfer function is realized in state-space form (Kailath, 1980)::

        x(n+1) = A x(n) + B w(n),    y(n) = H x(n) + v(n)

    with L = len(a) - 1 states, in one of three realizations (``mode``): 'observer' (default) and
    'controller' realize B(z)/A(z), and 'corrected' realizes the autoregressive (AR) model 1/A(z)
    (b is ignored), observing the one-step AR prediction H x(n) = -a[1:] [s(n-1), ..., s(n-L)].
    A standard Kalman filter (Joseph-form covariance update) runs forward over the samples and a
    Rauch-Tung-Striebel smoother runs backward over the filter results. NaN samples (and samples
    with r = inf) are missing: the filter skips their measurement update and only predicts.

    The innovations y(n) - H x_prior(n) are monitored over a sliding window of ``innov_wlen``
    samples: their mean power, normalized by the nominal innovation variance H P_prior H' + r, is
    the output ``eta``, which stays around 1 when the model and the noise variances fit the data.
    With gamma < 1 the excess innovation power is also used to track a nonstationary observation
    noise variance r (see ``gamma``). The filter applies to any signal with a known rational
    (e.g. AR fitted) spectrum, such as denoising or predicting a biosignal with an AR model.

    Parameters
    ----------
    y : array_like
        Noisy signal (vector, N samples; any amplitude unit); NaN samples are treated as missing.
    b, a : array_like
        Numerator and denominator of the model transfer function, len(b) < len(a); the state
        dimension is L = len(a) - 1. Both are normalized by a[0].
    q : float or None
        Variance of the driving noise w(n) of the model (units of y^2; None for the default var(y), NaN
        samples omitted).
    r : float, array_like or None
        Observation noise variance (units of y^2), a scalar or a vector with one value per sample (inf: the
        sample is treated as missing); None for the default var(y), NaN samples omitted.
    gamma : float or None
        Forgetting factor of the adaptation of r, 0 <= gamma <= 1 (None for the default 1, no
        adaptation). With gamma != 1, after each sample n,
        r[n+1] = gamma*r[n] + (1 - gamma)*max(v[n] - H P_prior[n] H', 0), where v[n] is the mean
        squared innovation over the last innov_wlen samples and H P_prior[n] H' + r[n] its nominal
        variance: a recursive exponential average with a time constant of about 1/(1 - gamma)
        samples, started at the given scalar r. With a vector r, each given value is blended with
        the innovation estimate instead: r[n+1] = gamma*r_given[n+1] + (1 - gamma)*
        max(v[n] - H P_prior[n] H', 0) (inf entries, missing samples, stay inf).
    innov_wlen : int
        Window length of the innovations monitoring and of the adaptation of r (samples,
        required). A window longer than y is capped at len(y) samples (the window is primed
        with the first min(innov_wlen, len(y)) entries of r).
    mode : {'observer', 'controller', 'corrected'}, optional
        State-space realization. 'observer' (default) and 'controller' realize B(z)/A(z) (see
        Notes); 'corrected' is an AR model (realizes 1/A(z) - 1, the one-step prediction of the AR
        process) and ignores b.
    predict_forward : int, optional
        Number of steps of the forward prediction outputs ``y_kf_pred`` and ``P_kf_pred``.
        Default 1 (one-step prediction).
    X0 : array_like, optional
        Initial state (L elements). Default (None): the minimum-norm state whose output is the
        median of y (NaN omitted), H X0 = median(y), i.e. pinv(H) median(y):
        [median(y), 0, ..., 0] in the 'observer' form, and H' median(y) / (H H') in the
        'controller' (H = b', b padded to L taps) and 'corrected' (H = -a[1:]) forms.
    P0 : float or array_like, optional
        Initial state covariance: a scalar (times the identity) or an L x L matrix. Default
        (None): 1e4*max(mean(y**2), eps)*eye(L) (NaN omitted) in the 'observer' and 'corrected'
        forms (states in the units of y), and that divided by b'b in the 'controller' form
        (states in the units of the input u of B(z), s(n) = b' [u(n-1), ..., u(n-L)], so that
        H P0 H' is again 1e4 times the power of y). This is a prior standard deviation 100 times
        the RMS of y, uninformative relative to the signal (as in smoothness_prior_filter_kalman).
        It does not depend on q, so with q = 0 the filter still adapts and the smoother is not
        singular; eps keeps it positive for an all-zero y.
    legacy : bool, optional
        True runs the non-recursive adaptation of r of the releases before 2026,
        r[n+1] = gamma*r_given[n+1] + (1 - gamma)*max(v[n] - H P_prior[n] H', 0) for a scalar r as
        well, which keeps r within a factor gamma of the given value. Default False. No effect with
        gamma = 1.

    Returns
    -------
    y_kf_prior : ndarray
        One-step-ahead prediction of the Kalman filter, before the measurement update (N,; units of
        y).
    y_kf_post : ndarray
        Kalman filter estimate of the signal (N,; units of y).
    y_ks : ndarray
        Kalman smoother estimate of the signal (N,; units of y). The signal outputs (with ``y_kf_pred``) are
        the estimates of the modeled signal s(n) in every mode: the observation combination
        H x(n) in the 'observer' (the first state) and 'controller' (b' x(n), b padded to L taps)
        forms; in the 'corrected' form, the AR process s(n) = x_1(n+1), estimated as H x(n)
        (s(n) less the driving noise w(n), which the samples up to n do not inform) and, by the
        smoother, as the first component of the smoothed state at n + 1.
    P_kf_prior, P_kf_post, P_ks : ndarray
        A priori and a posteriori error covariances of the Kalman filter state, and error
        covariance of the smoother state (L x L x N), in the squared units of the states, as P0
        (units of y^2 in the 'observer' and 'corrected' forms).
    kf_gain : ndarray
        Kalman gains (L x N).
    eta : ndarray
        Mean innovation power over the last innov_wlen samples normalized by its nominal variance
        H P_prior H' + r (N,; dimensionless). Around 1 when the filter is consistent with the data; persistently
        larger values indicate a model mismatch or an underestimated r.
    y_kf_pred : ndarray
        predict_forward-step-ahead prediction (N,; units of y; equal to y_kf_prior for predict_forward = 1).
    P_kf_pred : ndarray
        Error covariance of the predict_forward-step-ahead state prediction (L x L x N).
    r : ndarray
        Observation noise variances used (N,; units of y^2; adapted when gamma != 1).

    Notes
    -----
    The ARMA model is assumed to be in the form s(z)/w(z) = B(z)/A(z), with
    B(z) = b1 + b2 z^-1 + ... + bm z^-(m-1) and A(z) = a1 + a2 z^-1 + ... + an z^-(n-1), m < n.
    The state-space model realizes z^-(n-m) B(z)/A(z): the numerator is delayed to make the model
    strictly proper (a pure delay of the white input, which does not change the statistics of the
    modeled process).

    The 'corrected' form observes the one-step AR prediction -a[1:] @ x(n), not the AR process
    itself: its model is y(n) = s(n) - w(n) + v(n), its innovation variance leaves out q, so
    y_kf_post is not the minimum mean-square estimate of s(n). It is kept for backward
    compatibility; 'controller' with b = 1 realizes the same AR process 1/A(z) with the correct
    observation y(n) = s(n) + v(n).

    A given q or r of zero (all entries) gives a UserWarning (not an error): with q = 0 the states
    evolve deterministically and the measurements only correct the initial uncertainty P0 (the
    gain tends to zero, unless the model is unstable); with r = 0 the measurements are taken as
    exact.

    References
    ----------
    T. Kailath, Linear Systems, Prentice-Hall, 1980 (state-space realizations, p. 50).

    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965, doi:10.2514/3.3166.

    Examples
    --------
    Smooth a second-order AR process observed in white noise (defaults for q, r and gamma; a
    0.5 s window at the sampling frequency fs):

    >>> out = arma_filter_kalman(y, 1, [1, -1.5, 0.7], None, None, None, round(0.5 * fs))  # doctest: +SKIP
    >>> y_kf_post, y_ks = out[1], out[2]  # doctest: +SKIP
    """
    # Input arguments (innov_wlen is required; the zero-noise warnings precede the defaults)
    if innov_wlen is None or np.size(innov_wlen) == 0:
        raise ValueError("innov_wlen (the innovations monitoring window length, in samples) is required")
    y = np.asarray(y, dtype=float).ravel()
    T = len(y)
    warn_zero_noise("arma_filter_kalman", "q", q, "Q")
    warn_zero_noise("arma_filter_kalman", "r", r, "R")
    q = var(y[~np.isnan(y)]) if q is None else q  # NaN samples are missing
    r = var(y[~np.isnan(y)]) if r is None else r
    gamma = 1 if gamma is None else gamma
    wlen = int(innov_wlen)
    mode = mode or "observer"
    predict_forward = 1 if predict_forward is None else predict_forward
    b = np.asarray(b, dtype=float).ravel()
    a = np.asarray(a, dtype=float).ravel()
    if np.ndim(legacy) != 0:
        raise ValueError("legacy must be a logical scalar.")
    legacy = bool(legacy)
    if len(b) >= len(a):
        raise ValueError("model is not strictly proper")
    r_is_vector = np.ndim(r) != 0  # a per-sample r is blended per sample when adapted (see gamma)
    if np.ndim(r) == 0:
        r = np.full(T, float(r))
    else:
        r = np.asarray(r, dtype=float).ravel().copy()
        if len(r) != T:
            raise ValueError("r should either be a scalar or a vector with the same length as "
                             "the input signal")
        if gamma != 1:
            warnings.warn("r is a vector and gamma ~=1; r will be adapted over time.",
                          stacklevel=2)
    # State-space model: coefficients normalized by a[0]
    b = b / a[0]
    a = a / a[0]
    L = len(a) - 1
    b = np.concatenate([np.zeros(L - len(b)), b])  # numerator delayed to the state dimension (strictly proper model)
    # Realizations: T. Kailath, Linear Systems, 1980, p. 50
    shift = np.hstack([np.eye(L - 1), np.zeros((L - 1, 1))])
    if mode == "corrected":  # AR model 1/A(z); observes the one-step prediction -a[1:] x(n)
        A = np.vstack([-a[1:], shift])
        B = np.r_[1.0, np.zeros(L - 1)]
        H = -a[1:]
    elif mode == "controller":  # controller form: states u(n-1), ..., u(n-L) with u = w/A(z)
        A = np.vstack([-a[1:], shift])
        B = np.r_[1.0, np.zeros(L - 1)]
        H = b.copy()
    elif mode == "observer":  # observer form: the first state is the signal
        A = np.hstack([-a[1:, None], np.vstack([np.eye(L - 1), np.zeros((1, L - 1))])])
        B = b.copy()
        H = np.r_[1.0, np.zeros(L - 1)]
    else:
        raise ValueError("Undefined mode")
    BQB = np.outer(B, B) * q

    if X0 is None or np.size(X0) == 0:
        # Default X0: the minimum-norm state whose output is the median of y (NaN omitted),
        # H X0 = median(y), i.e. pinv(H) median(y); zero if H is zero
        hh = float(H @ H)
        x_prior = H * (np.nanmedian(y) / hh) if hh > 0 else np.zeros(L)
    else:
        x_prior = np.asarray(X0, dtype=float).ravel().copy()
        if x_prior.size != L:
            raise ValueError("X0 should be a vector of length L = len(a) - 1")
    if P0 is None or np.size(P0) == 0:
        # Default P0, uninformative relative to the signal and independent of q (with q = 0 the
        # filter still adapts and the smoother is not singular): P0_FACTOR times the power of y per
        # state, in the units of the state (those of y in the observer and corrected forms, those
        # of the input u of B(z) in the controller form, s = b' [u(n-1), ...]: about the power of y
        # over b'b)
        pw = signal_power(y)
        if mode == "controller":
            pw = pw / float(b @ b)
        P_prior = P0_FACTOR * pw * np.eye(L)
    elif np.size(P0) == 1:
        P_prior = float(np.ravel(P0)[0]) * np.eye(L)
    else:
        P_prior = np.asarray(P0, dtype=float).copy()
        if P_prior.shape != (L, L):
            raise ValueError("P0 should be a scalar or an L x L matrix (L = len(a) - 1)")
    x_pred, P_pred = x_prior.copy(), P_prior.copy()
    # Innovation power window, primed with the given r (the nominal innovation level); a window
    # longer than y is capped at its length
    run_pow = r[:min(wlen, T)].copy()
    # running (recursively adapted) observation noise variance, from the first finite r (the inf
    # entries of r mark missing samples and are kept as they are)
    finite_r = r[np.isfinite(r)]
    r_adapted = finite_r[0] if len(finite_r) else np.inf
    innov = np.zeros(T)
    X_pred, X_post, X_prior = np.zeros((L, T)), np.zeros((L, T)), np.zeros((L, T))
    P_kf_pred, P_kf_post, P_kf_prior = (np.zeros((L, L, T)) for _ in range(3))
    kf_gain = np.zeros((L, T))
    eta = np.zeros(T)
    I = np.eye(L)
    # Forward filtering stage
    for n in range(T):
        X_prior[:, n], P_kf_prior[:, :, n] = x_prior, P_prior
        X_pred[:, n], P_kf_pred[:, :, n] = x_pred, P_pred
        if not np.isnan(y[n]) and not np.isinf(r[n]):  # missing samples (NaN y or inf r) only predict
            innov[n] = y[n] - H @ x_prior
            v_nom = H @ P_prior @ H + r[n]
            K = P_prior @ H / v_nom
            x_post = x_prior + K * innov[n]
            IKH = I - np.outer(K, H)
            P_post = IKH @ P_prior @ IKH.T + np.outer(K, K) * r[n]  # Joseph form
        else:
            innov[n] = np.nan
            v_nom = np.inf
            K = np.zeros(L)
            x_post, P_post = x_prior, P_prior
        X_post[:, n], P_kf_post[:, :, n], kf_gain[:, n] = x_post, P_post, K
        # Innovation monitoring: mean squared innovation over the last innov_wlen samples versus
        # its nominal variance (eta ~ 1 for a consistent filter); with gamma != 1 its excess over
        # the prior part H P H' tracks a nonstationary observation noise r
        run_pow = np.concatenate([[innov[n] ** 2], run_pow[:-1]])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            v_prac = np.nanmean(run_pow)
        eta[n] = v_prac / v_nom
        if n < T - 1 and gamma != 1:
            if legacy or r_is_vector:  # per-sample blend of the given r[n+1] (vector r, or legacy)
                if np.isfinite(v_prac):
                    r[n + 1] = gamma * r[n + 1] + (1 - gamma) * max(v_prac - H @ P_prior @ H, 0)
            else:  # recursive: the previous adapted value; the innovation variance less H P H'
                if np.isfinite(v_prac):
                    r_adapted = gamma * r_adapted + (1 - gamma) * max(v_prac - H @ P_prior @ H, 0)
                if not np.isinf(r[n + 1]):  # inf: a missing sample, kept
                    r[n + 1] = r_adapted
        # Time update, then the predict_forward-step prediction without measurements
        x_prior = A @ x_post
        P_prior = A @ P_post @ A.T + BQB
        x_pred, P_pred = x_prior, P_prior
        for _ in range(int(predict_forward) - 1):
            x_pred = A @ x_pred
            P_pred = A @ P_pred @ A.T + BQB

    # Backward smoothing stage (Rauch-Tung-Striebel)
    P_ks = np.zeros_like(P_kf_post)
    P_ks[:, :, -1] = P_kf_post[:, :, -1]
    X_s = np.zeros_like(X_post)
    X_s[:, -1] = X_post[:, -1]
    for n in range(T - 2, -1, -1):
        S = _mrdivide(P_kf_post[:, :, n] @ A.T, P_kf_prior[:, :, n + 1])  # smoother gain
        X_s[:, n] = X_post[:, n] + S @ (X_s[:, n + 1] - X_prior[:, n + 1])
        P_ks[:, :, n] = P_kf_post[:, :, n] - S @ (P_kf_prior[:, :, n + 1] - P_ks[:, :, n + 1]) @ S.T
    # Outputs: the estimate of the modeled signal s(n), which is the first state only in the
    # observer form:
    # - 'observer': s(n) = H x(n) = x_1(n), the first state.
    # - 'controller': x(n) = [u(n-1), ..., u(n-L)] with u = w/A(z) (x_1(n+1) = -a[1:] x(n) +
    #   w(n)), and s(n) = H x(n) = sum_i b_i u(n-i) (b padded to L taps): the observation
    #   combination, not the first state (u(n-1), which is s(n + L - 1) for b = 1).
    # - 'corrected': same A and x(n) as 'controller'; the AR process is s(n) = x_1(n+1) =
    #   -a[1:] x(n) + w(n) (A(z) s(n) = w(n)), while H x(n) = s(n) - w(n) is its one-step
    #   prediction from s(n-1), ..., s(n-L) (the observation model 1/A(z) - 1). Since w(n) is
    #   independent of the samples up to n, the estimate of s(n) from them is H x(n) (H = the
    #   first row of A; prior, filter and prediction outputs); the smoother output is the first
    #   component of the next smoothed state, x_1(n+1) (H x(N) at the last sample).
    if mode == "corrected":
        y_ks = np.r_[X_s[0, 1:], H @ X_s[:, -1]]
    else:
        y_ks = H @ X_s
    return (H @ X_prior, H @ X_post, y_ks, P_kf_prior, P_kf_post, P_ks, kf_gain, eta,
            H @ X_pred, P_kf_pred, r)
