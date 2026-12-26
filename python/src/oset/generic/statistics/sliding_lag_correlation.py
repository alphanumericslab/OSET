"""
sliding_lag_correlation - Largest normalized cross-correlation of two signals, and its lag, in
a sliding window.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def _moving_average(v, half):
    """Mean of v over the centered window [n - half, n + half], truncated at the ends of the record."""
    n = v.size
    # Cumulative sums: the cost does not depend on the window length
    c = np.concatenate([[0.0], np.cumsum(v)])
    hi = np.minimum(np.arange(n) + half + 1, n)
    lo = np.maximum(np.arange(n) - half, 0)
    return (c[hi] - c[lo]) / (hi - lo)


def sliding_lag_correlation(x, y, wlen, max_lag, remove_mean=True):
    """Largest normalized cross-correlation of two signals, and its lag, in a sliding window.

    At every sample n and every lag l in [-max_lag, max_lag], the two segments x[m] and y[m + l]
    (m in a window of wlen samples centered on n) are compared by their correlation coefficient,

        r(n, l) = cov(x[m], y[m + l]) / (std(x[m]) std(y[m + l])),

    and the lag with the largest absolute correlation is returned with its correlation. Both
    segments are normalized by their own power, so the gains of x and y have no effect and
    abs(r) <= 1. The function follows slowly varying delays between two signals, such as the
    pulse transit time between an ECG and a pulse wave, or the delay between two respiration
    sensors.

    Parameters
    ----------
    x, y : array_like
        Signals: vectors of the same length, in any orientation and in any units (the units
        cancel in the correlation).
    wlen : int
        Window length (samples); an even value is increased by one, so that the window is
        centered. At the ends of the record the window is truncated to the available samples.
    max_lag : int
        Largest lag (samples), 0 <= max_lag < length of x.
    remove_mean : bool, optional
        True (default): the mean of each segment is removed (correlation coefficient). False:
        the segments are compared as they are (normalized inner product), for signals that
        are already zero-mean in every window (e.g. band-pass filtered).

    Returns
    -------
    corr : ndarray
        Correlation at the selected lag, per sample (1-D, the length of x; unitless, in
        [-1, 1]); 0 where one of the two segments is constant (or zero, with
        remove_mean=False) at every lag.
    lag : ndarray of int
        Selected lag (samples), per sample; positive when y is delayed relative to x (y[n]
        resembles x[n - lag]). When several lags give the same absolute correlation, the
        first one from -max_lag is kept.

    Raises
    ------
    ValueError
        If x and y differ in length, or wlen or max_lag is not an integer in its range.

    Notes
    -----
    Samples of y outside the record are taken as zero, so that the correlations at the first
    and last max_lag samples are computed from fewer nonzero products.

    The moving averages are computed from cumulative sums: the cost is proportional to the
    number of samples times the number of lags, whatever the window length. A segment whose
    variance is below 1e-12 times the variance of the whole signal is taken as constant (the
    round-off level of the cumulative sums).

    The MATLAB sliding_lag_correlation gives the same results.

    Examples
    --------
    A band-limited noise delayed by 12 samples and scaled by 7:

    >>> import numpy as np
    >>> from scipy.signal import lfilter
    >>> x = lfilter(np.ones(20) / 20, 1, np.random.default_rng(0).standard_normal(3000))
    >>> y = 7 * np.concatenate([np.zeros(12), x[:-12]])
    >>> corr, lag = sliding_lag_correlation(x, y, 401, 30)
    >>> int(lag[1500]), bool(corr[1500] > 0.999)
    (12, True)
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    n = x.size
    if y.size != n:
        raise ValueError("x and y must be vectors of the same length.")

    def is_integer(v):
        return isinstance(v, (numbers.Integral, numbers.Real)) and not isinstance(v, bool) and v == np.round(v)

    if not is_integer(wlen) or not 1 <= wlen <= n:
        raise ValueError(f"wlen must be a positive integer, at most the number of samples ({n}).")
    if not is_integer(max_lag) or not 0 <= max_lag < n:
        raise ValueError(f"max_lag must be a nonnegative integer smaller than the number of samples ({n}).")
    half = int(wlen) // 2  # the window is 2 half + 1 samples: an even wlen is increased by one
    max_lag = int(max_lag)

    # Local mean and power of x, common to all the lags
    mx = _moving_average(x, half) if remove_mean else np.zeros(n)
    vx = _moving_average(x ** 2, half) - mx ** 2

    # Segments below the round-off level of the cumulative sums are constant
    scale_x = np.mean(x ** 2) - (np.mean(x) ** 2 if remove_mean else 0.0)
    scale_y = np.mean(y ** 2) - (np.mean(y) ** 2 if remove_mean else 0.0)
    tiny = 1e-12 * scale_x * scale_y

    corr = np.zeros(n)
    lag = np.zeros(n, dtype=int)
    for k in range(-max_lag, max_lag + 1):
        # shifted[m] = y[m + k], zero outside the record
        shifted = np.zeros(n)
        shifted[max(0, -k):n - max(0, k)] = y[max(0, k):n + min(0, k)]

        # Covariance and variances over the same window, so that abs(r) <= 1 (Cauchy-Schwarz)
        ms = _moving_average(shifted, half) if remove_mean else np.zeros(n)
        power = vx * (_moving_average(shifted ** 2, half) - ms ** 2)
        with np.errstate(invalid="ignore", divide="ignore"):  # an all-constant signal has tiny = 0
            r = (_moving_average(x * shifted, half) - mx * ms) / np.sqrt(np.maximum(power, tiny))
        r[~(power > tiny)] = 0.0  # one of the segments is constant

        # Keep the lag of the largest absolute correlation at each sample (the first one in a tie)
        better = np.abs(r) > np.abs(corr)
        corr[better] = r[better]
        lag[better] = k
    return np.clip(corr, -1.0, 1.0), lag
