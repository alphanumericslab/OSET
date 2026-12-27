"""
notch_filter_kalman_ar - Power-line (single-frequency) noise removal with a linear Kalman filter and
smoother, using a second-order autoregressive (resonator) model of the sinusoid.

Revision History:
    2008: First release (KFNotch of the EEG phase analysis toolbox folder)
    2026: Renamed notch_filter_kalman_ar (briefly kalman_notch_filter_ar); Python implementation
    2026: The window of the adaptation of R is a required input in seconds (r_adapt_wlen_s, 4th
        argument; was fixed at ceil(fs/10) samples). Optional initial state X0 and covariance P0;
        a warning when the given Q or R is zero
    2026: Default Q = 1e-4*max(abs(x))**2, a variance (was 1e-4*max(abs(x)), in amplitude units),
        and default P0 = 1e4*max(mean(x**2), eps)*eye(2), independent of Q (was 1000*Q, zero with
        Q = 0). Docstring: the adapted R is biased upward by H P H'
    2026: A scalar P0 gives P0 * eye(2) as the first a priori covariance Pbar[:, :, 0] (was P0 in
        every entry, a singular matrix)
    2026: Docstring: a DC offset of x is removed with the notch for an offset-dominated x (the
        model has no DC mode); the remedy (Notes)
    2026 (v5.1.0): Help: the Q range is stated for a peak-normalized input; the Q, R and gamma
        ranges are starting values, with the check to tune them.
    2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2008-2026

References:
    R. Sameni, "A Kalman Notch Filter for Removing Power-Line Noise from Biomedical Signals",
    Technical Report, GIPSA-LAB, October 15th 2007.
    R. Sameni, "A linear Kalman notch filter for power-line interference cancellation", 16th CSI
    International Symposium on Artificial Intelligence and Signal Processing (AISP 2012), Shiraz,
    Iran, 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty
from oset.generic.filters._kalman_common import (
    notch_default_p0,
    notch_default_q,
    notch_filter_pass,
    notch_initial_values,
    var,
    warn_zero_noise,
)


def notch_filter_kalman_ar(x, f0, fs, r_adapt_wlen_s, Q=None, R=None, gamma=None, X0=None, P0=None):
    """Remove a sinusoid of frequency f0 with a Kalman filter and smoother (resonator model).

    The interference is modeled as a sinusoid of frequency f0: with w = 2*pi*f0/fs, any sinusoid
    of frequency f0 obeys the noiseless second-order recursion s(n) = 2*cos(w)*s(n-1) - s(n-2) (a
    resonator with poles on the unit circle at +-w). The state is X(n) = [s(n), s(n-1)],
    X(n+1) = A X(n) + B v(n), A = [[2 cos w, -1], [1, 0]], B = [1, 0], where the process noise v
    (variance Q) lets the amplitude and phase of the interference drift slowly. The observation is
    x(n) = H X(n) + e(n), H = [1, 0], where e, the signal of interest (variance R), plays the role
    of the observation noise. A Kalman filter tracks the interference, a Rauch-Tung-Striebel
    smoother refines it with the future samples, and each estimate is subtracted from x. The
    ratio Q/R sets the notch bandwidth: a small Q/R gives a narrow notch that adapts slowly to
    amplitude changes of the interference. Optionally R is adapted to the recent squared
    innovations, for nonstationary signals. notch_filter_kalman is the same filter with a
    rotation state model.

    Parameters
    ----------
    x : array_like
        Noisy signal (vector, any orientation; any amplitude unit; the outputs are 1-D).
    f0 : float
        Notch frequency (Hz).
    fs : float
        Sampling frequency (Hz).
    r_adapt_wlen_s : float
        Window length of the adaptation of R (s; required), converted to ceil(r_adapt_wlen_s*fs)
        samples; R is the mean squared innovation over this window, weighted by 1 - gamma (no
        effect with gamma = 1).
    Q : float, optional
        Variance of the model errors (process noise of s(n)). Default (None):
        1e-4*max(abs(x))**2, in the units of x^2; with the default R = var(x) the ratio Q/R does
        not depend on the units of x (the outputs scale with x).
    R : float, optional
        Variance of the signal of interest (the observation noise of the sinusoid model; units of
        x^2).
        Default (None): var(x).
    gamma : float, optional
        Adaptation rate of R, 0 < gamma <= 1 (1: fixed R). Default (None): 1. At each sample
        R <- gamma*R + (1 - gamma)*m, with m the mean squared innovation over the window. The
        expected squared innovation is H P H' + R (the prior part included), so the adapted R is
        biased upward by H P H' (arma_filter_kalman subtracts it).
    X0 : array_like, optional
        Initial state (2 elements). Default (None): [x[1], x[0]].
    P0 : float or array_like, optional
        Initial state covariance: a scalar (times the identity) or a 2 x 2 matrix. Default (None):
        1e4*max(mean(x**2), eps)*eye(2): the state [s(n), s(n-1)] holds two samples of the
        interference (units of x), so the prior standard deviation is 100 times the RMS of x,
        uninformative relative to the signal (as in smoothness_prior_filter_kalman); the first
        samples set the state. It does not depend on Q, so with Q = 0 the filter still adapts and
        the smoother is not singular; eps keeps it positive for a zero x.

    Returns
    -------
    y1 : ndarray
        Signal after the Kalman filter notch (causal), shape (N,), units of x.
    y2 : ndarray
        Signal after the Kalman smoother notch (non-causal), shape (N,), units of x.
    Pbar : ndarray
        A priori state covariance matrices (2 x 2 x N; units of x^2).
    Phat : ndarray
        A posteriori state covariance matrices of the filter (2 x 2 x N; units of x^2).
    PSmoothed : ndarray
        State covariance matrices of the smoother (2 x 2 x N; units of x^2).
    Kgain : ndarray
        Kalman gains (2 x N; dimensionless).

    Notes
    -----
    A given Q or R of zero gives a UserWarning (not an error): with Q = 0 the states evolve
    deterministically and the measurements only correct the initial uncertainty P0 (the gain tends
    to zero, unless the model is unstable); with R = 0 the measurements are taken as exact.

    1. The following are starting values, not validated settings. Q: for a peak-normalized input
       (max(abs(x)) = 1), start between 1e-6 and 1e-3; for another amplitude scale, multiply these
       values by max(abs(x))^2 (the default Q is 1e-4*max(abs(x))^2).
    2. R is the variance of the signal of interest, which is less than var(x): depending on the
       amplitude of the power-line noise, start between 1e-6*var(x) and 0.1*var(x).
    3. With gamma < 1, R is adapted in time; start with gamma between 0.7 and 0.99. To tune Q, R and
       gamma, inspect the residual spectral peak at f0 and compare the neighboring frequencies before
       and after filtering.
    4. Only the frequency f0 is removed, not its harmonics: apply the filter to each harmonic
       separately if needed.
    5. DC offset: the resonator state model has no DC mode (its eigenvalues are exp(+-1j*w)), so
       an offset of x is not interference but part of the observation noise (the signal of
       interest, modeled as zero mean); it passes with the DC gain of the notch, which falls as
       Q/R grows. The default Q scales with max(abs(x))**2, which includes the offset, while the
       default R = var(x) does not, so for x dominated by an offset (max(abs(x)) >> std(x)) the
       default notch is wide and removes most of the offset: a channel at a level of about 1 with
       fluctuations of std 0.01 comes out at a level of about 0.05. To keep the offset, remove the
       mean (or the baseline) first and add it back, ``mu = x.mean()``,
       ``y1, y2 = notch_filter_kalman_ar(x - mu, f0, fs, wlen_s)[:2]``, then ``y1 + mu`` and
       ``y2 + mu``; or give Q and R for the notch bandwidth needed.

    Examples
    --------
    50 Hz removal from an ECG (fs in Hz), with a 3 s adaptation window of R:

    >>> y2 = notch_filter_kalman_ar(ecg, 50, fs, 3, None, None, 0.99)[1]  # doctest: +SKIP
    """
    if r_adapt_wlen_s is None or np.size(r_adapt_wlen_s) == 0:
        raise ValueError("r_adapt_wlen_s (the observation covariance adaptation window length, in seconds) "
                         "is required")
    x = np.asarray(x, dtype=float).ravel()
    # Warn on a user-given zero Q or R, then fill the defaults
    warn_zero_noise("notch_filter_kalman_ar", "Q", Q, "Q")
    warn_zero_noise("notch_filter_kalman_ar", "R", R, "R")
    Q = notch_default_q(x) if empty(Q) else float(Q)  # a variance (units of x^2)
    R = var(x) if empty(R) else float(R)
    gamma = 1.0 if empty(gamma) else float(gamma)
    # Resonator model of the interference: state [s(n), s(n-1)], process noise on s(n) only
    w = 2 * np.pi * f0 / fs
    A = np.array([[2 * np.cos(w), -1.0], [1.0, 0.0]])
    H = np.array([1.0, 0.0])
    BQBT = np.array([[Q, 0.0], [0.0, 0.0]])
    X0, P0 = notch_initial_values(x, X0, P0, notch_default_p0(x))
    # Kalman filter with the adaptation of R, then the Rauch-Tung-Striebel smoother
    Xhat, X, Pbar, Phat, PS, K = notch_filter_pass(x, A, H, BQBT, P0, R, gamma,
                                                   int(np.ceil(float(r_adapt_wlen_s) * fs)), "inv", X0=X0)
    # Subtract the estimated interference s(n), the first state component
    return x - Xhat[0], x - X[0], Pbar, Phat, PS, K
