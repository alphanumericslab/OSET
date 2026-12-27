"""
ecg_den_smoothness_priors_kf - ECG denoising by a Kalman filter and smoother with a smoothness prior.

Revision History:
    2015: First release (MATLAB, ECGSmoothnessPriorsDenoiserKF)
    2026: Renamed from ECGSmoothnessPriorsDenoiserKF; computed by smoothness_prior_filter_kalman;
        Python port. The adaptation window wlen is renamed q_adapt_wlen (samples; required).
    2026: Optional initial state X0 and covariance P0 (keyword arguments). Default X0: the state
        of a constant signal equal to x[0] (was a ramp of slope x[0] per sample); default P0:
        large, diagonal and full rank, relative to the signal power (was 100*Q on the last state
        only, rank 1). This removes the start-up error and the divergence of an offset signal, the
        LinAlgError of a signal that starts with exact zeros, and the order > 2 limit of the
        smoother. Warning when the given Q or R is zero.
    2026: Help: an omitted Q takes the default of smoothness_prior_filter_kalman, now 1e-4*R
        (was 1e-6).
    2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

from oset.generic.filters._kalman_common import warn_zero_noise
from oset.generic.filters.smoothness_prior_filter_kalman import smoothness_prior_filter_kalman


def ecg_den_smoothness_priors_kf(x, order, R, Q, gamma, Qadapt, q_adapt_wlen, *, X0=None, P0=None):
    """ECG denoising by a Kalman filter and smoother with a smoothness prior.

    The ECG is modeled as the output of 1/(1 - z^-1)^order driven by white noise of variance Q,
    i.e. its order-th finite difference is white (a random walk for order 1, an integrated random
    walk for order 2), and is observed in white noise of variance R. The model is written in
    observer state-space form, filtered by a Kalman filter (Joseph-form covariance update) and
    smoothed by the Rauch-Tung-Striebel smoother. Two adaptations make the filter follow the
    non-stationary ECG: R tracks the mean squared innovation of the last q_adapt_wlen samples
    with the rate gamma (R <- gamma*R + (1 - gamma)*mean), and, with Qadapt, Q is scaled by the
    ratio of the local power of x over the last q_adapt_wlen samples to its overall power, so the
    prior is relaxed on the high-energy QRS complexes and tightened on the low-amplitude segments.
    This is the stochastic (state-space) counterpart of the penalized least-squares
    smoothness-prior filters (ecg_den_lti_smoother, ecg_den_seg_wise_smoother). The computation
    is done by smoothness_prior_filter_kalman, which also offers an H-infinity filter of the same
    model.

    Parameters
    ----------
    x : array_like
        Noisy ECG (vector; any amplitude unit).
    order : int
        Order of the smoothness prior (e.g. 2).
    R : float
        Initial observation noise variance (units of x^2).
    Q : float or None
        Variance of the driving noise (units of x^2). None for the default of
        smoothness_prior_filter_kalman, 1e-4*R (relative to the given R; it was 1e-6).
    gamma : float
        Adaptation rate of R, 0 < gamma <= 1 (1: fixed R).
    Qadapt : bool
        Adapt Q to the energy of the last q_adapt_wlen samples.
    q_adapt_wlen : int
        Window length (samples; required) of the adaptation of Q and R and of the innovation
        whiteness monitor alpha.
    X0 : array_like or None, optional
        Initial state (order elements; None for the default, the state of a constant signal
        equal to x[0]).
    P0 : float or array_like or None, optional
        Initial state covariance (a scalar times the identity, or order x order; None for the
        default 1e4*max(mean(x**2), eps)*eye(order), uninformative relative to the signal). For a
        stable filter the effect of X0 and P0 vanishes over time. See
        smoothness_prior_filter_kalman for the details.

    Returns
    -------
    y1, y2 : ndarray
        Kalman filter (causal) and Kalman smoother (non-causal) outputs: the denoised ECG (units
        of x).
    Pbar, Phat, PSmoothed : ndarray
        A priori, filter and smoother state covariance matrices (order x order x N; units of x^2).
    Kgain : ndarray
        Kalman gains (order x N; dimensionless).
    alpha : ndarray
        Normalized innovation power averaged over q_adapt_wlen samples (dimensionless); values near 1 indicate a
        consistent filter.

    Notes
    -----
    A given Q or R of zero gives a UserWarning (not an error): with Q = 0 the states evolve
    deterministically and the measurements only correct the initial uncertainty P0 (the gain tends
    to zero, unless the model is unstable); with R = 0 the measurements are taken as exact. The
    same warnings of smoothness_prior_filter_kalman are suppressed during the call.

    References
    ----------
    Sameni, R. (2017). Online filtering using piecewise smoothness priors: Application to normal
    and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63.
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Second-order prior, 0.5 s adaptation window at the sampling frequency fs:

    >>> y2 = ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-6, 0.9, True, round(0.5 * fs))[1]  # doctest: +SKIP
    """
    warn_zero_noise("ecg_den_smoothness_priors_kf", "Q", Q, "Q")
    warn_zero_noise("ecg_den_smoothness_priors_kf", "R", R, "R")
    with warnings.catch_warnings():  # the warnings above replace those of the called filter
        warnings.filterwarnings("ignore", message="smoothness_prior_filter_kalman: [QR] ",
                                category=UserWarning)
        return smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, hinf=False,
                                              X0=X0, P0=P0)
