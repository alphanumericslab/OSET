"""
exponential_fit_sliding - Local exponential growth or decay rate of a positive signal, by
log-linear regression in a sliding window.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def exponential_fit_sliding(x, wlen, fs=1.0, causal=True):
    """Local exponential growth or decay rate of a positive signal, by log-linear regression in a
    sliding window.

    In every window of wlen samples the model x(t) = a exp(g t) is fitted by a least-squares line
    to log(x): the slope of the line is the rate g. It is the growth (g > 0) or decay (g < 0)
    rate of a quantity that changes by a constant ratio per unit of time, such as a recovery or
    washout curve, the envelope of a damped oscillation or a case count; 1 / |g| is the time
    constant and log(2) / |g| the doubling time or half-life.

    Parameters
    ----------
    x : array_like
        Signal (vector, any orientation; any units), strictly positive and without NaN.
    wlen : int
        Window length (samples), from 2 to the number of samples. For a centered window
        (causal False) an even value is increased by one.
    fs : float, optional
        Sampling frequency (Hz, or samples per time unit), > 0. Default 1 (the rate is then per
        sample).
    causal : bool, optional
        True (default): the window ends at each sample (the rate uses the past only and lags a
        change by about half a window); False: the window is centered on the sample.

    Returns
    -------
    rate : ndarray
        Rate g at each sample (1-D, the length of x; 1/s when fs is in Hz, otherwise per time
        unit of fs); NaN where the window is incomplete (the first wlen - 1 samples of a causal
        window; the first and last (wlen - 1) / 2 samples of a centered one).
    fit : ndarray
        Value of the fitted exponential at each sample (1-D; units of x); NaN where the window
        is incomplete.

    Raises
    ------
    ValueError
        If x is not strictly positive (or has NaN), wlen is not an integer between 2 and the
        number of samples, or fs is not positive.

    Notes
    -----
    The regression on the logarithm is the maximum-likelihood fit for multiplicative
    (log-normal) noise. With additive noise the logarithm weights the small samples more, and
    the rate of a decaying signal is biased when the signal approaches the noise level.

    The MATLAB exponential_fit_sliding gives the same results.

    Examples
    --------
    >>> import numpy as np
    >>> t = np.arange(100) / 10
    >>> rate, fit = exponential_fit_sliding(3 * np.exp(-0.4 * t), 11, 10.0)
    >>> round(float(rate[-1]), 6)
    -0.4
    """
    x = np.asarray(x, dtype=float).ravel()
    if x.size == 0 or not np.all(x > 0) or not np.all(np.isfinite(x)):
        raise ValueError("x should be strictly positive and finite.")
    if not isinstance(wlen, numbers.Real) or isinstance(wlen, bool) or wlen != np.round(wlen):
        raise ValueError("wlen should be an integer between 2 and the number of samples.")
    wlen = int(wlen)
    if not causal and wlen % 2 == 0:
        wlen += 1  # a centered window has an odd length
    if not 2 <= wlen <= x.size:
        raise ValueError("wlen should be an integer between 2 and the number of samples.")
    if not fs > 0:
        raise ValueError("fs should be positive.")

    # An exponential is a line in the logarithm: one regression per window
    y = np.lib.stride_tricks.sliding_window_view(np.log(x), wlen)
    t = np.arange(wlen) - (wlen - 1) / 2  # centered, so the slope and the mean decouple

    # Least-squares slope (per sample) and mean of each window
    slope = y @ t / (t @ t)
    level = y.mean(axis=1)

    # Position of the output sample in the window: its end (causal) or its center
    at = (wlen - 1) / 2 if causal else 0.0
    start = wlen - 1 if causal else (wlen - 1) // 2
    rate = np.full(x.size, np.nan)
    fit = np.full(x.size, np.nan)
    rate[start:start + slope.size] = slope * fs
    fit[start:start + slope.size] = np.exp(level + slope * at)
    return rate, fit
