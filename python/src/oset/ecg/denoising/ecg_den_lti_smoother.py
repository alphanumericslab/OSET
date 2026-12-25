"""
ecg_den_lti_smoother - Linear time-invariant (LTI) ECG denoising by penalized
least squares with smoothness priors (Tikhonov regularization), implemented as
a zero-phase IIR filter.

Revision History:
    2015: First release
    2020: Modified to work with multichannel signals
    2023: Renamed from deprecated version ECGSmoothnessPriorsDenoiserLTI
    2026: Python port

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import filtfilt


def ecg_den_lti_smoother(x, filter_param=None, SmoothnessFactor=None, mode=None,
                         stable_pole_mag_th=None):
    """Linear time-invariant ECG denoising by penalized least squares with smoothness priors.

    Each channel x is smoothed by the y that minimizes

        ||x - y||^2 + lambda * ||h * y||^2   (mode 0), or
        ||h * y||^2 + gamma * ||x - y||^2    (mode 1),

    where h * y is the convolution of y with a high-pass "roughness" filter h (by default the
    second-order difference, so the penalty is the energy of the second derivative). For long
    signals the minimizer is the LTI filter Y(z) = X(z) / (1 + lambda * Phi(z)) (mode 0) or
    gamma * X(z) / (Phi(z) + gamma) (mode 1), with Phi(z) = H(z) H(1/z) the autocorrelation of h.
    The denominator is a symmetric polynomial whose roots come in reciprocal pairs; its roots
    inside the unit circle give a stable causal factor p(z), and running 1/p(z) forward and
    backward (filtfilt) realizes the noncausal zero-phase smoother. The numerator sum(p) sets the
    gain at DC to one, so the baseline level of the ECG is preserved. Larger lambda (smaller
    gamma) gives a smoother output with a lower cut-off frequency.

    Parameters
    ----------
    x : array_like
        Input ECG (channels x samples), or a vector (any amplitude unit).
    filter_param : int or array_like, optional
        Difference order (scalar) or the roughness filter impulse response h. Default: None
        (second-order difference).
    SmoothnessFactor : float, optional
        Non-negative smoothness penalty (lambda in mode 0, gamma in mode 1; dimensionless for a
        finite-difference h). Default: 1.0, with a
        warning. Change it by orders of magnitude to see its effect.
    mode : {0, 1}, optional
        0: fixed smoothness penalty (lambda); 1: fixed MSE penalty (gamma). Default: 0, with a
        warning. Other values raise ValueError.
    stable_pole_mag_th : float, optional
        Magnitude below which a root of the denominator is considered inside the unit circle
        (stable) and kept in the causal factor. Default: 0.9999.

    Returns
    -------
    y : ndarray
        Denoised ECG, same shape and units as ``x``.

    Notes
    -----
    The signal should not be shorter than the filter length (filtfilt needs three times the
    filter order).

    References
    ----------
    Sameni, R. (2017). Online filtering using piecewise smoothness priors: Application to normal
    and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63 (Section 4).
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Smooth a noisy ECG with a second-order difference prior and lambda = 10:

    >>> y = ecg_den_lti_smoother(x, 2, 10, 0)  # doctest: +SKIP
    """
    # Roughness filter: the given impulse response or a finite difference of the given order
    if filter_param is None or np.size(filter_param) == 0:
        d = 2
        h = np.diff(np.r_[np.zeros(d), 1.0, np.zeros(d)], d)
    elif np.size(filter_param) == 1:
        d = int(np.ravel([filter_param])[0])
        h = np.diff(np.r_[np.zeros(d), 1.0, np.zeros(d)], d)
    else:
        h = np.asarray(filter_param, dtype=float).ravel()
    if SmoothnessFactor is None:
        SmoothnessFactor = 1.0
        warnings.warn("Using default SmoothnessFactor = 1.0. Consider specifying the smoothness "
                      "factor", stacklevel=2)
    if mode is None:
        mode = 0
        warnings.warn("Using default mode = 0. Consider specifying the mode. See the function's "
                      "help for details.", stacklevel=2)
    th = 0.9999 if stable_pole_mag_th is None else stable_pole_mag_th
    # Autocorrelation of h: the coefficients of Phi(z) = H(z) H(1/z), centered at mid (lag zero)
    phi = np.convolve(h, h[::-1])
    mid = (len(phi) - 1) // 2
    # Denominator of the smoother: 1 + lambda*Phi(z) (mode 0) or Phi(z) + gamma (mode 1)
    if mode == 0:
        gg = phi * SmoothnessFactor
        gg[mid] += 1
    elif mode == 1:
        gg = phi.copy()
        gg[mid] += SmoothnessFactor
    else:
        raise ValueError("Undefined mode")
    # Spectral factorization: the roots inside the unit circle form the stable causal factor
    # p(z); the forward-backward pass of 1/p(z), with gain sum(p) for unit DC gain, gives
    # 1/(p(z)p(1/z))
    r = np.roots(gg)
    p = np.real_if_close(np.poly(r[np.abs(r) < th]))
    return filtfilt([np.sum(p)], p, np.asarray(x, dtype=float), axis=-1)
