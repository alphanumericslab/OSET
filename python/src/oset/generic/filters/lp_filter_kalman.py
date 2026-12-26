"""
lp_filter_kalman - Lowpass filtering with a first-order Kalman filter and smoother.

Revision History:
    2006: First release.
    2023: Renamed from deprecated version KLPFilter.
    2026: Python port. The observation noise adaptation and innovation monitoring windows are
        required inputs in samples (r_adapt_wlen, innov_wlen; were the optional VarWinlen and
        VarWinlen1, by default 1/10 of the signal length).
    2026: The channel mean is added back to y_hat and y_bar too (it was added to y_smoothed
        only). Optional initial state X0 and variance P0 (defaults unchanged). Help: the adapted
        R is biased upward by H P H' (no code change).
    2026: Optional q_mode: 'stationary-variance' sets the driving-noise variance Q so that the
        stationary variance of the model equals that of the lowpass filtered data (default
        'lowpass-variance', Q = var(bw), unchanged). Help: fc is the design cut-off of the
        prototype; the effective response of the smoother (passband gain and cut-off) is stated
        in the Notes.
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it raised a padding-length error).

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt, var


def lp_filter_kalman(y, fc, r_adapt_wlen, innov_wlen, gamma=None, X0=None, P0=None, q_mode=None):
    """Lowpass filtering with a first-order Kalman filter and smoother.

    Each channel (made zero-mean) is modeled as a first-order lowpass (autoregressive) process
    observed in white noise::

        x(n+1) = alpha x(n) + (1 - alpha) w(n),    y(n) = x(n) + v(n)

    where alpha is the pole of the first-order lowpass filter (1 - alpha)/(1 - alpha z^-1) whose
    forward-backward (zero-phase) response |H|^2 is -3 dB at fc. The noise variances are
    estimated from the data: Q from the variance of the zero-phase lowpass filtered channel (see
    q_mode) and R the variance of its residual (the highpass part). A scalar Kalman filter runs forward and a
    Rauch-Tung-Striebel smoother backward; the smoother output is the lowpass filtered signal.
    With gamma = 1 (default) the gain settles to that of a fixed filter after the initial
    transient; with gamma < 1 the observation noise variance R is tracked by an exponential
    average of the mean squared innovation over r_adapt_wlen samples, so the Kalman gain follows
    the local balance of signal and noise.

    The whiteness of the innovations is monitored by ``a``, the mean of the squared innovations
    normalized by their nominal variance H P H' + R over innov_wlen samples (about 1 when the
    model fits the data). Typical uses are the extraction of slow trends or baseline wander from
    biosignals with a data-driven, adaptively weighted lowpass filter.

    Parameters
    ----------
    y : array_like
        Input data, a vector or a matrix (channels x samples), in any units. A vector in any
        orientation (1-D, 1 x N or N x 1) is one channel, and the outputs have the shape of the
        input.
    fc : float
        -3 dB cut-off frequency of the zero-phase first-order prototype, normalized by the
        sampling frequency (cut-off in Hz divided by the sampling frequency in Hz). It is the
        design cut-off of the model, not the cut-off of the smoother output (see Notes).
    r_adapt_wlen : int
        Length of the window used for adapting the observation noise variance (samples;
        required).
    innov_wlen : int
        Length of the window used for monitoring the whiteness of the innovations (samples;
        required).
    gamma : float, optional
        Forgetting factor of the observation noise variance update,
        R <- gamma*R + (1 - gamma)*mean(innovations**2) over the last r_adapt_wlen samples.
        Default 1 (no adaptation, R fixed). The adapted R is the average of the squared
        innovations, whose expected value is H P H' + R (the prior part included), so it is
        biased upward by H P H' (arma_filter_kalman subtracts it).
    X0 : float or array_like, optional
        Initial state, in the units of y (the lowpass signal at the first sample, channel mean
        included): a scalar for all channels or one value per channel. Default (None): the first
        sample of the zero-phase lowpass filtered channel (filtfilt of the first-order lowpass at
        fc).
    P0 : float or array_like, optional
        Initial state variance (units of y**2): a scalar for all channels or one value per
        channel. Default (None): 1000*Q, with Q the driving-noise variance of the model selected
        by q_mode (so it scales with the chosen Q): large, so the first samples set the state.
    q_mode : str, optional
        How the driving-noise variance Q of the model is set from var(bw), the variance of the
        zero-phase lowpass filtered channel (None for the default 'lowpass-variance'):

        - 'lowpass-variance': Q = var(bw) (the 2006 heuristic). The stationary variance of the
          model, (1 - alpha)/(1 + alpha)*Q, is then smaller than var(bw) (0.053*var(bw) for
          alpha = 0.9).
        - 'stationary-variance': Q = var(bw)*(1 + alpha)/(1 - alpha), so the stationary variance
          of the model equals var(bw).

    Returns
    -------
    y_smoothed : ndarray
        Kalman smoother output, the lowpass filtered data (same shape and units as y).
    a : ndarray
        Innovation whiteness measure (dimensionless): the mean normalized squared innovation over the last
        innov_wlen samples. It should be close to 1; values that stay between about 0.5 and 2
        indicate a relatively white innovation and a well-tuned filter.
    y_hat : ndarray
        Kalman filter a posteriori estimate (units of y).
    y_bar : ndarray
        Kalman filter a priori estimate (units of y).

    Notes
    -----
    The filter runs on the zero-mean channels; the channel means are added back to all three
    estimates (``y_smoothed``, ``y_hat``, ``y_bar``). The process and observation noise
    variances Q and R are estimated from the data (not inputs).

    Effective response. In steady state (gamma = 1) the smoother is the noncausal Wiener filter
    of the model: the driving noise w of variance Q gives the power spectrum
    (1 - alpha)^2 Q / |1 - alpha exp(-j 2 pi f)|^2 = Q Hzp(f), with
    Hzp(f) = (1 - alpha)^2 / (1 - 2 alpha cos(2 pi f) + alpha^2) the zero-phase prototype response
    (Hzp(fc) = 1/sqrt(2)), so the smoother response is::

        G(f) = rho Hzp(f) / (1 + rho Hzp(f)),   rho = Q/R.

    Its passband (zero frequency) gain is rho/(1 + rho) < 1, and it is -3 dB below that gain
    (G(f) = G(0)/sqrt(2)) where Hzp(f) = (1/sqrt(2)) / (1 + rho (1 - 1/sqrt(2))): the effective
    cut-off is above fc and tends to fc as rho tends to 0. With the default Q, rho = var(bw)/R is
    the ratio of the lowpass and highpass powers of the data; 'stationary-variance' multiplies it
    by (1 + alpha)/(1 - alpha), which brings the passband gain closer to 1 and raises the
    effective cut-off. For fc = 0.01 (alpha = 0.907) and rho = 1: 'lowpass-variance' gives a
    passband gain of 0.5 and an effective cut-off of 0.014; 'stationary-variance' (rho = 20.5)
    gives 0.954 and 0.047 (cut-offs normalized by the sampling frequency). With gamma < 1, R and
    hence rho change over time.

    References
    ----------
    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965, doi:10.2514/3.3166.

    Examples
    --------
    Slow trend of a biosignal: 0.2 Hz cut-off, R adapted over 3 s and the innovations monitored
    over 0.5 s at the sampling frequency fs:

    >>> y_smoothed = lp_filter_kalman(y, 0.2 / fs, round(3 * fs), round(0.5 * fs))[0]  # doctest: +SKIP
    """
    if r_adapt_wlen is None or np.size(r_adapt_wlen) == 0:
        raise ValueError("r_adapt_wlen (the observation noise adaptation window length, in samples) is required")
    if innov_wlen is None or np.size(innov_wlen) == 0:
        raise ValueError("innov_wlen (the innovation monitoring window length, in samples) is required")
    y = np.asarray(y, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    y2 = (y.T if y.ndim == 2 and y.shape[1] == 1 else np.atleast_2d(y)).copy()
    n_ch, T = y2.shape
    VarWinlen = int(r_adapt_wlen)
    VarWinlen1 = int(innov_wlen)
    gamma = 1.0 if gamma is None else gamma
    X0_user = P0_user = None
    if X0 is not None and np.size(X0) > 0:
        X0_user = np.asarray(X0, dtype=float).ravel()
        if X0_user.size not in (1, n_ch):
            raise ValueError("X0 should be a scalar or a vector with one value per channel")
        X0_user = X0_user * np.ones(n_ch)
    if P0 is not None and np.size(P0) > 0:
        P0_user = np.asarray(P0, dtype=float).ravel()
        if P0_user.size not in (1, n_ch):
            raise ValueError("P0 should be a scalar or a vector with one value per channel")
        P0_user = P0_user * np.ones(n_ch)
    q_mode = "lowpass-variance" if q_mode is None or q_mode == "" else str(q_mode).lower()
    if q_mode not in ("lowpass-variance", "stationary-variance"):
        raise ValueError("q_mode should be 'lowpass-variance' or 'stationary-variance'")
    # First-order lowpass model: pole alpha such that the forward-backward response
    # |H|^2 = (1 - alpha)^2 / (1 - 2 alpha cos(2 pi fc) + alpha^2) equals k = 1/sqrt(2) (-3 dB) at fc
    k = np.sqrt(2) / 2
    c, s = np.cos(2 * np.pi * fc), np.sin(2 * np.pi * fc)
    alpha = (1 - k * c - np.sqrt(2 * k * (1 - c) - k**2 * s**2)) / (1 - k)
    A, B = alpha, 1 - alpha
    y_smoothed = np.zeros_like(y2)
    y_hat = np.zeros_like(y2)
    y_bar = np.zeros_like(y2)
    a = np.zeros_like(y2)
    for i in range(n_ch):
        # The filter runs on the zero-mean channel; the mean is added back to the outputs
        ymean = np.mean(y2[i])
        obs = y2[i] - ymean
        # Noise variances from the data: Q from the zero-phase lowpass part, R from the residual
        bw = filtfilt([1 - alpha], [1, -alpha], obs)
        Q = var(bw)
        if q_mode == "stationary-variance":
            # the stationary variance (1 - alpha)/(1 + alpha)*Q of the model equals var(bw)
            Q = Q * (1 + alpha) / (1 - alpha)
        R = var(obs - bw)
        Xminus = bw[0] if X0_user is None else X0_user[i] - ymean  # the filter runs on the zero-mean channel
        Pminus = 1000 * Q if P0_user is None else P0_user[i]
        Xhat, Phat = np.zeros(T), np.zeros(T)
        Xbar, Pbar = np.zeros(T), np.zeros(T)
        mem = np.zeros(VarWinlen) + R  # squared innovations for the R update, primed with R
        mem1 = np.ones(VarWinlen1)  # normalized squared innovations, primed with their nominal value 1
        # Forward Kalman filter (scalar, H = 1; every sample is observed)
        for t in range(T):
            Xbar[t], Pbar[t] = Xminus, Pminus
            K = Pminus / (Pminus + R)
            Pplus = (1 - K) * Pminus * (1 - K) + K * R * K  # Joseph form (stays nonnegative)
            innov = obs[t] - Xminus
            Xplus = Xminus + K * innov
            # Innovation whiteness (normalized by the nominal innovation variance) and the R update
            # from the mean squared innovation (no change for gamma = 1)
            mem1 = np.concatenate([[innov**2 / (Pminus + R)], mem1[:-1]])
            a[i, t] = np.mean(mem1)
            mem = np.concatenate([[innov**2], mem[:-1]])
            R = gamma * R + (1 - gamma) * np.mean(mem)
            Xminus = A * Xplus
            Pminus = A * Pplus * A + B * Q * B
            Xhat[t], Phat[t] = Xplus, Pplus
        # Backward Rauch-Tung-Striebel smoother
        X = np.zeros(T)
        X[-1] = Xhat[-1]
        for t in range(T - 2, -1, -1):
            S = Phat[t] * A / Pbar[t + 1]
            X[t] = Xhat[t] + S * (X[t + 1] - Xbar[t + 1])
        y_smoothed[i] = X + ymean
        y_hat[i] = Xhat + ymean
        y_bar[i] = Xbar + ymean
    shape = y.shape
    return (y_smoothed.reshape(shape), a.reshape(shape), y_hat.reshape(shape),
            y_bar.reshape(shape))
