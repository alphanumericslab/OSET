"""
resample_sliding_median - Uniform resampling of an irregularly sampled signal, by the median of
the samples in a sliding time window.

Revision History:
    2025: First release.
    2026 (v5.1.0): First version in OSET: unsorted and repeated sample times accepted; the
        number of samples of each window is an output.
    2026 (v5.1.1): Window edges compared as elapsed times, with the rounding error of the time
        stamps as tolerance: the samples of a window no longer depend on the origin of the
        times.

Authors:
    Reza Sameni, 2025-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def resample_sliding_median(x, tx, dt, wlen):
    """Resample an irregularly sampled signal on a uniform time grid, by the median of the samples in
    a sliding time window.

    Each output sample is the median of the input samples whose times are within wlen / 2 of the
    output time. The median rejects isolated outliers (a misdetected beat in a heart-rate series,
    a spurious reading), and, unlike an interpolation, a gap longer than the window stays empty
    (NaN) instead of being bridged. It suits slowly varying series that are sampled at irregular
    instants and more densely than the output grid: beat-to-beat heart rate, breath-to-breath
    measures, blood pressure readings.

    Parameters
    ----------
    x : array_like
        Signal samples (vector, any orientation; any units). NaN samples are ignored.
    tx : array_like
        Sample times (vector, same length as x; s or any time unit), in any order, without NaN.
    dt : float
        Interval of the output grid (units of tx), > 0.
    wlen : float
        Length of the window (units of tx), > 0. A window shorter than dt leaves the samples
        between two windows unused.

    Returns
    -------
    y : ndarray
        Resampled signal (1-D; units of x); NaN where the window holds no sample.
    ty : ndarray
        Output times (1-D; units of tx): min(tx), min(tx) + dt, ... up to max(tx).
    count : ndarray of int
        Number of samples in the window of each output sample (1-D).

    Raises
    ------
    ValueError
        If x and tx do not have the same length or are empty, tx has NaN or Inf, or dt or wlen
        is not positive.

    Notes
    -----
    The window is closed: samples at exactly wlen / 2 from the output time are included. The times
    are compared as times elapsed since min(tx), with a tolerance equal to the rounding error of
    double-precision time stamps (4 eps times the largest time or the span, 9e-14 at 100 s), so that
    the windows do not depend on the origin of the times. With an even number of samples in the
    window the median is the mean of the two middle ones.

    The MATLAB resample_sliding_median gives the same results (as row vectors).

    Examples
    --------
    >>> y, ty, count = resample_sliding_median([1.0, 2.0, 50.0, 3.0, 4.0], [0.0, 0.4, 0.5, 0.6, 2.0], 1.0, 1.5)
    >>> y.tolist(), ty.tolist(), count.tolist()
    ([2.5, 3.0, 4.0], [0.0, 1.0, 2.0], [4, 3, 1])
    """
    x = np.asarray(x, dtype=float).ravel()
    tx = np.asarray(tx, dtype=float).ravel()
    if x.size != tx.size or x.size == 0:
        raise ValueError("x and tx should be non-empty vectors of the same length.")
    if not np.all(np.isfinite(tx)):
        raise ValueError("tx should not contain NaN or Inf.")
    if not dt > 0 or not wlen > 0:
        raise ValueError("dt and wlen should be positive.")

    # Elapsed times from the first sample. Rounding error of the comparisons below: eps / 2 of the
    # largest time for each of the two stamps of a difference, and at most 2.5 eps of the span for
    # the subtractions, dt, wlen and the grid; 4 eps of the larger one bounds the sum
    t_first = tx.min()
    span = tx.max() - t_first
    tol = 4 * np.finfo(float).eps * max(np.max(np.abs(tx)), span)

    # Uniform output grid over the span of the sample times
    elapsed = dt * np.arange(int(np.floor((span + tol) / dt)) + 1)
    ty = t_first + elapsed

    # Valid samples in the order of their times
    keep = ~np.isnan(x)
    order = np.argsort(tx[keep], kind="stable")
    x = x[keep][order]
    tx = tx[keep][order] - t_first

    # Samples in the window of each output time: both ends of the window move forward only
    y = np.full(ty.size, np.nan)
    count = np.zeros(ty.size, dtype=int)
    first = 0
    stop = 0
    reach = wlen / 2 + tol
    for i in range(ty.size):
        while first < tx.size and tx[first] - elapsed[i] < -reach:
            first += 1
        stop = max(stop, first)
        while stop < tx.size and tx[stop] - elapsed[i] <= reach:
            stop += 1
        count[i] = stop - first
        if count[i]:
            y[i] = np.median(x[first:stop])
    return y, ty, count
