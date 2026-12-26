"""
outlier_filter - Replace outlier samples by the mean or median of a sliding window around them.

Revision History:
    2023: First release.
    2026: Python port.
    2026: A one-sample record is returned unchanged, as in MATLAB (it raised an AxisError).
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and returned unchanged).

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import prctile


def outlier_filter(x_raw, method, half_wlen, percentile):
    """Replace outlier samples by the mean or median of a sliding window around them.

    For each channel, the threshold is the given percentile of the absolute first differences
    |x(t+1) - x(t)| over the whole record, a robust scale of the sample-to-sample variation of
    the signal. Each sample is compared with the mean ('MEAN') or median ('MEDIAN') of the window
    of 2*half_wlen + 1 samples centered on it (truncated at the record edges); when its absolute
    deviation from that local average reaches the threshold, it is replaced by the local average.
    Other samples remain unchanged. All decisions use the raw input (the replacements do not feed
    back into later windows). The median is the robust choice for isolated spikes; the mean
    spreads a spike into its window average.

    Applications: outlier and spike removal, smoothing of heart-rate (RR) time series, and
    preprocessing for QRS detection or baseline wander removal.

    Parameters
    ----------
    x_raw : array_like
        Raw input signal, a vector or a matrix (channels x samples); any amplitude unit. A vector
        in any orientation (1-D, 1 x N or N x 1) is one channel, and the output has the shape of
        the input.
    method : {'MEAN', 'MEDIAN'}
        Local average used as reference and replacement (required; any other value raises
        ValueError).
    half_wlen : int
        Half length of the sliding window (samples); the window spans t - half_wlen ...
        t + half_wlen.
    percentile : float
        Percentile (0-100) of the absolute first differences used as the threshold; a higher
        percentile replaces fewer samples.

    Returns
    -------
    x_filtered : ndarray
        Filtered signal, same shape and units as ``x_raw``.

    Examples
    --------
    Remove spurious beats from an RR-interval series (s):

    >>> rr_clean = outlier_filter(rr, "MEDIAN", 5, 90)  # doctest: +SKIP
    """
    x = np.asarray(x_raw, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    if method == "MEAN":
        op = np.mean
    elif method == "MEDIAN":
        op = np.median
    else:
        raise ValueError("Undefined method")
    if x2.shape[1] < 2:  # one-sample record: no first difference, nothing to replace (as MATLAB)
        return x2.copy().reshape(x.shape)
    # Per-channel threshold: a percentile of the absolute first differences (sample-to-sample scale)
    th = prctile(np.abs(np.diff(x2, axis=1)), percentile, 2).reshape(-1)
    T = x2.shape[1]
    out = x2.copy()
    # Compare each sample with its local average (centered window, truncated at the edges) and
    # replace it when it deviates by the threshold or more
    for t in range(T):
        avg = op(x2[:, max(0, t - half_wlen):min(T - 1, t + half_wlen) + 1], axis=1)
        rep = np.abs(x2[:, t] - avg) >= th
        out[rep, t] = avg[rep]
    return out.reshape(x.shape)
