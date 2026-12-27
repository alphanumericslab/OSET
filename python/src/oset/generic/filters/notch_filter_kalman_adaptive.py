"""
notch_filter_kalman_adaptive - Powerline interference removal with a Kalman notch filter and
smoother whose model-error variance adapts to the innovations.

Revision History:
    2008: First release.
    2026: Python port; renamed from KFNotch2 (snake_case; the MATLAB KFNotch2 remains as a
        deprecated wrapper).
    2026: The innovation averaging window of the adaptation of Q is a required input in seconds
        (q_adapt_wlen_s, 4th argument); it was the optional 5th input Wlen in samples, by default
        ceil(0.1*fs).
    2026: Optional initial state X0 and covariance P0; a warning when the given Qbar is zero.
        Default Qbar = 1e-4*max(abs(x))**2, a variance (was 1e-4*max(abs(x)), in amplitude
        units), and default P0 = 1e4*max(mean(x**2), eps)*eye(2), independent of Qbar (was
        2*Qbar, small).
    2026: A scalar P0 gives P0 * eye(2) as the first a priori covariance Pbar[:, :, 0] (was P0 in
        every entry, a singular matrix)
    2026: Optional observation noise variance R (8th input, units of x^2; default 1, the former
        fixed value), with a warning when the given R is zero; Qbar/R and its unit dependence
        documented.
    2026: Scale-invariant defaults R = var(x) and Qbar = 1e-6*var(x) (were R = 1 and
        Qbar = 1e-4*max(abs(x))**2, which depend on the units of x); optional defaults (9th
        input), 'legacy' for the former defaults. The MATLAB KFNotch2 passes 'legacy'.
    2026 (v5.1.1): Help and warning text of a zero Qbar or R corrected: with Qbar = 0 the
        measurements still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2008-2026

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
    warn_zero_noise,
)

QBAR_R_RATIO = 1e-6  # default Qbar / R (scale-invariant defaults)


def notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, Qbar=None, X0=None, P0=None, R=None,
                                 defaults=None):
    """Powerline interference removal with a Kalman notch filter and smoother whose model-error
    variance adapts to the innovations.

    The interference s(n) at f0 is modeled as a second-order resonator, the sampled sinusoid
    recursion s(n+1) = 2 cos(w) s(n) - s(n-1) (w = 2 pi f0 / fs) driven by a small model error,
    and is observed in the recorded signal, which plays the role of observation noise::

        [s(n+1), s(n)] = A [s(n), s(n-1)] + [1, 0] e(n),   A = [[2 cos w, -1], [1, 0]]
        x(n) = H [s(n), s(n-1)] + mean(x) + v(n),          H = [1, 0]

    with var(v) = R (default var(x)). The variance of the model error is adapted at every sample from
    the innovations::

        Q = Qbar * mean( innovation**2 / (H P_prior H' + R) )

    over the last q_adapt_wlen_s seconds. When the innovations exceed their nominal variance
    (e.g. the amplitude or phase of the interference changes) Q grows and the notch widens to
    track the change; when they are consistent with the model Q stays near Qbar and the notch
    stays narrow (Sameni, 2007). Qbar/R sets the notch bandwidth and the adaptation speed (a
    larger ratio gives a wider notch that tracks changes faster): since Qbar and R are variances
    in the units of x^2, the ratio, and so the filter, depends on the recording units (e.g. mV vs
    uV) unless both scale with x^2. The defaults R = var(x) and Qbar = 1e-6*var(x) do, so the
    filter is scale-invariant (x in uV instead of mV gives outputs 1000 times larger, the same
    filter); defaults='legacy' gives the former defaults R = 1 and Qbar = 1e-4*max(abs(x))**2,
    which depend on the units of x. A Kalman filter
    runs forward and a Rauch-Tung-Striebel smoother backward; the interference estimates are
    subtracted from x, so the outputs keep the signal of interest (e.g. ECG) and its mean.

    Parameters
    ----------
    x : array_like
        Noisy signal (vector, any orientation; the outputs are 1-D), in any units (e.g. mV or
        uV); the outputs are in the units of x.
    f0 : float
        Notch (interference) frequency (Hz).
    fs : float
        Sampling frequency (Hz).
    q_adapt_wlen_s : float
        Innovation averaging window length of the adaptation of Q (s; required), converted to
        ceil(q_adapt_wlen_s*fs) samples.
    Qbar : float, optional
        Nominal variance of the model errors, in the units of x^2 (e.g. mV^2). Default (None):
        1e-6*max(var(x), eps), so Qbar/R = 1e-6 with the default R (see defaults); with
        defaults='legacy', 1e-4*max(abs(x))**2 (the original factor 1e-4, so for a peak-normalized
        x, max(abs(x)) = 1, it is the original default 1e-4*max(abs(x))).
    X0 : array_like, optional
        Initial state (2 elements). Default (None): [x[1], x[0]].
    P0 : float or array_like, optional
        Initial state covariance: a scalar (times the identity) or a 2 x 2 matrix. Default (None):
        1e4*max(mean(x**2), eps)*eye(2): the state [s(n), s(n-1)] holds two samples of the
        interference (units of x), so the prior standard deviation is 100 times the RMS of x,
        uninformative relative to the signal (as in smoothness_prior_filter_kalman); the first
        samples set the state. It does not depend on Qbar; eps keeps it positive for a zero x.
    R : float, optional
        Observation noise variance, in the units of x^2 (e.g. mV^2). Default (None):
        max(var(x), eps), the variance of x (N - 1 normalization, as notch_filter_kalman; eps
        keeps it positive for a constant x); with defaults='legacy', 1 (the original value).
        Qbar/R sets the notch bandwidth and adaptation speed.
    defaults : str, optional
        Defaults of Qbar and R when they are not given (None for 'scale-invariant'):

        - 'scale-invariant': R = var(x), Qbar = 1e-6*var(x); both scale with x^2, so the filter
          does not depend on the units of x;
        - 'legacy': R = 1, Qbar = 1e-4*max(abs(x))**2, the former defaults (they depend on the
          units of x).

        A given Qbar or R is used as given with either value.

    Returns
    -------
    y1, y2 : ndarray
        Signal after the Kalman filter and the Kalman smoother notch (N,).
    Pbar, Phat, PSmoothed : ndarray
        A priori, filter and smoother state covariance matrices (2 x 2 x N).
    Kgain : ndarray
        Kalman gains (2 x N).

    Notes
    -----
    - A given Qbar of zero gives a UserWarning (not an error): with Q = 0 the states evolve
      deterministically and the measurements only correct the initial uncertainty P0 (the gain
      tends to zero, unless the model is unstable); a given R of zero gives a UserWarning (the
      measurements are then taken as exact).
    - Default pair: on a PTB sample ECG (leads I-III, 25 s, 1 kHz, mV, a 0.05 mV 50 Hz line
      added, 0.1 s window) the error of the output against the clean lead was 0.11, 0.24, 0.37 %
      with the defaults, 0.09, 1.8, 0.95 % with the legacy defaults, and 100 % with the legacy
      defaults and the same leads in uV (the legacy defaults depend on the units). R = var(x)
      with the legacy Qbar gave 31-52 %: a very wide notch
      (Qbar/R = 1e-4*(max(abs(x))/std(x))**2, 3e-3 to 8e-3 on ECG).
    - The adapted Q may become zero internally (an all-zero innovation window) without a warning.

    References
    ----------
    R. Sameni, "A Kalman Notch Filter for Removing Power-Line Noise from Biomedical Signals",
    Technical Report, GIPSA-LAB, October 15th 2007.
    R. Sameni, "A linear Kalman notch filter for power-line interference cancellation", 16th CSI
    International Symposium on Artificial Intelligence and Signal Processing (AISP 2012), Shiraz,
    Iran, 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817.

    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965, doi:10.2514/3.3166.

    Examples
    --------
    Remove 50 Hz mains from an ECG sampled at fs, with a 0.5 s innovation averaging window for
    the adaptation of Q:

    >>> y2 = notch_filter_kalman_adaptive(ecg, 50, fs, 0.5)[1]  # doctest: +SKIP
    """
    if q_adapt_wlen_s is None or np.size(q_adapt_wlen_s) == 0:
        raise ValueError("q_adapt_wlen_s (the innovation averaging window length of the model-error variance "
                         "adaptation, in seconds) is required")
    x = np.asarray(x, dtype=float).ravel()
    defaults = "scale-invariant" if empty(defaults) or defaults == "" else defaults
    if not (isinstance(defaults, str) and defaults.lower() in ("scale-invariant", "legacy")):
        raise ValueError("defaults must be 'scale-invariant' or 'legacy'")
    legacy = defaults.lower() == "legacy"
    # Variance of x (units of x^2), floored at eps: the scale-invariant defaults of R and Qbar
    var_x = max(float(np.var(x, ddof=1)), float(np.finfo(float).eps))
    warn_zero_noise("notch_filter_kalman_adaptive", "Qbar", Qbar, "Q")
    if not empty(Qbar):
        Qbar = float(Qbar)  # a variance (units of x^2)
    elif legacy:
        Qbar = notch_default_q(x)  # legacy: 1e-4*max(abs(x))**2
    else:
        # QBAR_R_RATIO times the variance of x, so Qbar/R = QBAR_R_RATIO with the default R; 1e-6
        # gave the smallest error of the factors tried (1e-6, 1e-5, 1e-4) on PTB ECG leads with a
        # 50 Hz line (see Notes)
        Qbar = QBAR_R_RATIO * var_x
    warn_zero_noise("notch_filter_kalman_adaptive", "R", R, "R")
    # Observation noise variance (units of x^2); default var(x) (legacy: 1, the original value)
    R = float(R) if not empty(R) else (1.0 if legacy else var_x)
    Wlen = int(np.ceil(float(q_adapt_wlen_s) * fs))  # Q adaptation window (samples)
    # Resonator model of the interference at w = 2 pi f0 / fs (rad/sample)
    w = 2 * np.pi * f0 / fs
    A = np.array([[2 * np.cos(w), -1.0], [1.0, 0.0]])
    H = np.array([1.0, 0.0])
    B = np.array([1.0, 0.0])
    # Default X0 = [x[1], x[0]] (the first two samples as [s(n), s(n-1)]) and the default P0
    X0, P0 = notch_initial_values(x, X0, P0, notch_default_p0(x))
    # Forward Kalman filter with the adaptive Q (fixed R, observation offset mean(x)) and
    # backward RTS smoother; the interference estimates (first state) are subtracted from x
    Xhat, X, Pbar, Phat, PS, K = notch_filter_pass(x, A, H, None, P0, R, 1.0, 0, "solve",
                                                   adaptive_q=(Qbar, B, Wlen, float(np.mean(x))), X0=X0)
    return x - Xhat[0], x - X[0], Pbar, Phat, PS, K
