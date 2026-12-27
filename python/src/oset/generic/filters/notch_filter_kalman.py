"""
notch_filter_kalman - Power-line (single-frequency) noise removal with a linear Kalman filter and
smoother (rotation state model).

Revision History:
    2008: First release
    2010: Rotation state model
    2026: Renamed from KFNotch; Python implementation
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


def notch_filter_kalman(x, f0, fs, r_adapt_wlen_s, Q=None, R=None, gamma=None, X0=None, P0=None):
    """Remove a sinusoid of frequency f0 (e.g. power-line noise) with a Kalman filter and smoother.

    The interference is modeled as a sinusoid of frequency f0: with w = 2 pi f0/fs, a pair of
    state components rotated by the angle w at every sample, X[k+1] = A X[k] + v[k],
    A = [[cos w, -sin w], [sin w, cos w]], generates a sinusoid of frequency f0 whose amplitude
    and phase can drift slowly through the process noise v (variance Q per state). The
    observation is x[k] = H X[k] + s[k], H = [1, 1], where s, the signal of interest (variance
    R), plays the role of the observation noise. A Kalman filter tracks the interference, a
    Rauch-Tung-Striebel smoother refines it with the future samples, and each estimate is
    subtracted from x. The ratio Q/R sets the notch bandwidth: a small Q/R gives a narrow notch
    that adapts slowly to amplitude changes of the interference. Optionally R is adapted to the
    recent squared innovations, for nonstationary signals.

    Parameters
    ----------
    x : array_like
        Noisy signal (vector of any orientation; any amplitude unit; the outputs are 1-D).
    f0 : float
        Notch frequency (Hz).
    fs : float
        Sampling frequency (Hz).
    r_adapt_wlen_s : float
        Window length of the adaptation of R (s; required), converted to ceil(r_adapt_wlen_s*fs)
        samples; R is the mean squared innovation over this window, weighted by 1 - gamma (no
        effect with gamma = 1).
    Q : float, optional
        Variance of the model errors (per state component). Default (None)
        1e-4*max(abs(x))**2, in the units of x^2; for a peak-normalized x (max(abs(x)) = 1) it
        equals the original default 1e-4*max(abs(x)), and with the default R = var(x) the ratio
        Q/R does not depend on the units of x (the outputs scale with x).
    R : float, optional
        Variance of the signal of interest (the observation noise of the sinusoid model; units of
        x^2).
        Default (None) var(x).
    gamma : float, optional
        Adaptation rate of R, 0 < gamma <= 1 (1: fixed R). Default (None) 1. At each sample
        R <- gamma R + (1 - gamma) m, with m the mean squared innovation over the window. The
        expected squared innovation is H P H' + R (the prior part included), so the adapted R is
        biased upward by H P H' (arma_filter_kalman subtracts it).
    X0 : array_like, optional
        Initial state (2 elements). Default (None): [x[1], x[0]].
    P0 : float or array_like, optional
        Initial state covariance: a scalar (times the identity) or a 2 x 2 matrix. Default (None):
        1e4*max(mean(x**2), eps)*eye(2): both state components are samples of the interference
        (units of x), so the prior standard deviation is 100 times the RMS of x, uninformative
        relative to the signal (as in smoothness_prior_filter_kalman); the first samples set the
        state. It does not depend on Q, so with Q = 0 the filter still adapts and the smoother is
        not singular; eps keeps it positive for a zero x.

    Returns
    -------
    y1 : ndarray
        Signal after the Kalman filter notch (causal), shape (N,), units of x.
    y2 : ndarray
        Signal after the Kalman smoother notch (non-causal), shape (N,), units of x.
    Pbar, Phat, PSmoothed : ndarray
        A priori, filter (a posteriori) and smoother state covariance matrices (2 x 2 x N; units of
        x^2).
    Kgain : ndarray
        Kalman gains (2 x N; dimensionless).

    Raises
    ------
    ValueError
        If r_adapt_wlen_s is missing, X0 does not have 2 elements or P0 is neither a scalar nor
        2 x 2.

    Notes
    -----
    The following are starting values, not validated settings. Q: for a peak-normalized input
    (max(abs(x)) = 1), start between 1e-6 and 1e-3; for another amplitude scale, multiply these
    values by max(abs(x))^2 (the default Q is 1e-4*max(abs(x))^2). R is the variance of the signal
    of interest, which is less than var(x): depending on the amplitude of the power-line noise,
    start between 1e-6*var(x) and 0.1*var(x). With gamma < 1, R is adapted in time; start with gamma
    between 0.7 and 0.99. To tune Q, R and gamma, inspect the residual spectral peak at f0 and
    compare the neighboring frequencies before and after filtering.
    Only f0 is removed, not its harmonics: apply the filter to each harmonic if needed.

    DC offset: the rotation state model has no DC mode (its eigenvalues are exp(+-1j*w)), so an
    offset of x is not interference but part of the observation noise (the signal of interest,
    modeled as zero mean); it passes with the DC gain of the notch, which falls as Q/R grows. The
    default Q scales with max(abs(x))**2, which includes the offset, while the default
    R = var(x) does not, so for x dominated by an offset (max(abs(x)) >> std(x)) the default
    notch is wide and removes most of the offset: a channel at a level of about 1 with
    fluctuations of std 0.01 comes out at a level of about 0.05. The original KFNotch defaults behave
    the same. To keep the offset, remove the mean (or the baseline) first and add it back,
    ``mu = x.mean()``, ``y1, y2 = notch_filter_kalman(x - mu, f0, fs, wlen_s)[:2]``, then
    ``y1 + mu`` and ``y2 + mu``; or give Q and R for the notch bandwidth needed.

    A given Q or R of zero gives a UserWarning (not an error): with Q = 0 the states evolve
    deterministically and the measurements only correct the initial uncertainty P0 (the gain tends
    to zero, unless the model is unstable); with R = 0 the measurements are taken as exact.

    References
    ----------
    R. Sameni, "A Kalman Notch Filter for Removing Power-Line Noise from Biomedical Signals",
    Technical Report, GIPSA-LAB, October 15th 2007.
    R. Sameni, "A linear Kalman notch filter for power-line interference cancellation", 16th CSI
    International Symposium on Artificial Intelligence and Signal Processing (AISP 2012), Shiraz,
    Iran, 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817.

    Examples
    --------
    50 Hz removal from an ECG (fs in Hz), with a 3 s adaptation window of R:

    >>> y2 = notch_filter_kalman(ecg, 50, fs, 3, None, None, 0.99)[1]  # doctest: +SKIP
    """
    if r_adapt_wlen_s is None or np.size(r_adapt_wlen_s) == 0:
        raise ValueError("r_adapt_wlen_s (the observation covariance adaptation window length, in seconds) "
                         "is required")
    x = np.asarray(x, dtype=float).ravel()
    warn_zero_noise("notch_filter_kalman", "Q", Q, "Q")
    warn_zero_noise("notch_filter_kalman", "R", R, "R")
    Q = notch_default_q(x) if empty(Q) else float(Q)  # a variance (units of x^2)
    R = var(x) if empty(R) else float(R)
    gamma = 1.0 if empty(gamma) else float(gamma)
    # State model: rotation by w = 2 pi f0/fs per sample, the observation is the sum of the two
    # components (H = [1 1]), independent process noise of variance Q on each.
    w = 2 * np.pi * f0 / fs
    A = np.array([[np.cos(w), -np.sin(w)], [np.sin(w), np.cos(w)]])
    H = np.array([1.0, 1.0])
    X0, P0 = notch_initial_values(x, X0, P0, notch_default_p0(x))
    # Forward Kalman filter (with the adaptation of R) and RTS smoother; pinv gain as in MATLAB.
    Xhat, X, Pbar, Phat, PS, K = notch_filter_pass(x, A, H, Q * np.eye(2), P0, R, gamma,
                                                   int(np.ceil(float(r_adapt_wlen_s) * fs)), "pinv", X0=X0)
    # Signal minus the filtered and the smoothed interference estimates.
    return x - H @ Xhat, x - H @ X, Pbar, Phat, PS, K
