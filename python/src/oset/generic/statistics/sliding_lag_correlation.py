"""
sliding_lag_correlation - Largest normalized cross-correlation of two signals, and its lag, in
a sliding window.

Revision History:
    2026 (v5.1.0): First version.
    2026 (v5.1.1): The window sums are computed about a sample of each window: an offset, a step
        or a drift no longer costs precision.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


class _CenteredWindows:
    """Sums over the centered windows [i - half, i + half] of the n samples of a record, truncated at its ends,
    without differences of long cumulative sums.

    The record is cut in blocks of one window length. A window covers the end of one block and the start of the
    next one, so its sum is a sum from the block limit backward plus one from the block limit forward, of samples
    of this window only. The sample at the block limit (the last sample of the record when the limit is past it) is
    in the window: it is the reference that is subtracted from the samples, so that an offset, a step or a drift
    elsewhere in the record does not affect the precision.
    """

    def __init__(self, n, half):
        self.n, self.half, self.wlen = n, half, 2 * half + 1
        num = -(-(n + half) // self.wlen)  # number of block limits, at the samples 0, wlen, 2 wlen, ...
        self.shape = (num + 1, self.wlen)  # one block of zeros before the record
        self.limits = np.minimum(np.arange(num) * self.wlen, n - 1)
        self.count = np.minimum(np.arange(n) + half + 1, n) - np.maximum(np.arange(n) - half, 0)

    def split(self, v, remove_reference):
        """Blocks before and after each block limit (zero outside the record), minus the reference sample when
        remove_reference is true, and the reference of the window of each sample."""
        ref = v[self.limits] if remove_reference else np.zeros(self.limits.size)
        blocks = np.zeros(self.shape)
        inside = slice(self.wlen, self.wlen + self.n)
        blocks.ravel()[inside] = v
        valid = np.zeros(self.shape)
        valid.ravel()[inside] = 1.0
        before = (blocks[:-1] - ref[:, None]) * valid[:-1]
        after = (blocks[1:] - ref[:, None]) * valid[1:]
        return before, after, np.repeat(ref, self.wlen)[self.half:self.half + self.n]

    def sum(self, before, after):
        """Sum over the window of each sample, from the blocks before and after the limits."""
        total = np.cumsum(after, axis=1)
        total[:, :-1] += np.cumsum(before[:, :0:-1], axis=1)[:, ::-1]
        return total.ravel()[self.half:self.half + self.n]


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

    The moments of each window are summed about a sample of the window itself, over the samples of
    the window only, so that an offset, a step or a drift of x or y costs no precision; the cost is
    proportional to the number of samples times the number of lags, whatever the window length.
    With remove_mean, a segment whose standard deviation is not above the rounding error of its
    values (the machine epsilon times their magnitude) is taken as constant.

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

    # Deviations of x from the reference of each window, their sum and the energy of the segment (about its
    # mean with remove_mean), common to all the lags
    windows = _CenteredWindows(n, half)
    eps = np.finfo(float).eps

    def segments(v):
        before, after, ref = windows.split(v, remove_mean)
        total = windows.sum(before, after) if remove_mean else np.zeros(n)
        energy = windows.sum(before ** 2, after ** 2) - total ** 2 / windows.count
        # Not constant: the variance is above that of the rounding of the values
        varies = energy > windows.count * (eps * ref) ** 2
        return before, after, total, energy, varies

    x_before, x_after, x_sum, x_energy, x_varies = segments(x)

    corr = np.zeros(n)
    lag = np.zeros(n, dtype=int)
    for k in range(-max_lag, max_lag + 1):
        # shifted[m] = y[m + k], zero outside the record
        shifted = np.zeros(n)
        shifted[max(0, -k):n - max(0, k)] = y[max(0, k):n + min(0, k)]

        # Covariance and energies over the same window, so that abs(r) <= 1 (Cauchy-Schwarz)
        y_before, y_after, y_sum, y_energy, y_varies = segments(shifted)
        cross = windows.sum(x_before * y_before, x_after * y_after) - x_sum * y_sum / windows.count
        r = np.zeros(n)  # stays zero where one of the segments is constant
        ok = x_varies & y_varies
        r[ok] = cross[ok] / (np.sqrt(x_energy[ok]) * np.sqrt(y_energy[ok]))

        # Keep the lag of the largest absolute correlation at each sample (the first one in a tie)
        better = np.abs(r) > np.abs(corr)
        corr[better] = r[better]
        lag[better] = k
    return np.clip(corr, -1.0, 1.0), lag  # rounding only: abs(r) <= 1
