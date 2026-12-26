"""
signal_align_xcorr - Alignment of two signals at the lag of their largest correlation
coefficient.

Revision History:
    2025: First release.
    2026 (v5.1.0): First version in OSET: the signal that starts later is padded at its
        beginning (the other one was padded, which doubled the misalignment); correlation
        coefficient of the overlapping samples at each lag; signals of different lengths.

Authors:
    Reza Sameni, 2025-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def signal_align_xcorr(x, y, max_lag, min_overlap=None, fill_value=np.nan):
    """Align two signals on a common time axis, at the lag of their largest correlation coefficient.

    Two recordings of the same activity that were started at different instants (two devices, two
    files) are shifted relative to each other by an unknown number of samples. For every lag
    from -max_lag to max_lag the correlation coefficient of the overlapping samples of x[n] and
    y[n + lag] is computed; the lag of the largest coefficient is selected. Unlike the peak of the
    raw cross-correlation, the coefficient is normalized over the overlap, so it does not favor
    the small lags (long overlaps) and does not depend on the gains and offsets of the signals.
    The signal that starts later is then padded at its beginning, and the shorter one at its end.

    Parameters
    ----------
    x, y : array_like
        Signals (vectors, any orientation, possibly of different lengths; any units), sampled at
        the same frequency, without NaN.
    max_lag : int
        Largest lag searched in each direction (samples), >= 0.
    min_overlap : int, optional
        Smallest number of overlapping samples for a lag to be considered, >= 2. Default
        (None): half the length of the shorter signal, which avoids the chance correlations of
        short overlaps.
    fill_value : float, optional
        Value of the padded samples. Default NaN.

    Returns
    -------
    x_aligned, y_aligned : ndarray
        Aligned signals (1-D, of equal lengths; units of x and y): x_aligned[n] and
        y_aligned[n] are simultaneous.
    lag : int
        Delay of y relative to x (samples): x[n] matches y[n + lag]. Positive when y starts
        earlier (the event seen at x[n] is seen lag samples later in y).
    corr : float
        Correlation coefficient of the overlapping samples at this lag (unitless, -1 to 1).

    Raises
    ------
    ValueError
        If x or y is empty or has NaN, max_lag is not a nonnegative integer, min_overlap is not
        an integer >= 2, or no lag in the range has min_overlap overlapping samples on which
        both signals vary.

    Notes
    -----
    The correlation is signed: for a signal of inverted polarity, align x with -y. Among equal
    correlations the most negative lag is selected. The lag has a resolution of one sample and is
    constant over the record; sliding_lag_correlation follows a lag that drifts.

    The MATLAB signal_align_xcorr gives the same results (as row vectors).

    Examples
    --------
    >>> import numpy as np
    >>> z = np.sin(np.arange(200) ** 1.5 / 40)
    >>> xa, ya, lag, corr = signal_align_xcorr(z[30:180], 2 * z[:150] + 1, 50)
    >>> lag, round(corr, 6), xa.size
    (30, 1.0, 180)
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    if x.size == 0 or y.size == 0 or np.isnan(x).any() or np.isnan(y).any():
        raise ValueError("x and y should be non-empty vectors without NaN.")

    def is_integer(v):
        return isinstance(v, numbers.Real) and not isinstance(v, bool) and v == np.round(v)

    if not is_integer(max_lag) or max_lag < 0:
        raise ValueError("max_lag should be a nonnegative integer (samples).")
    if min_overlap is None:
        min_overlap = max(2, min(x.size, y.size) // 2)
    elif not is_integer(min_overlap) or min_overlap < 2:
        raise ValueError("min_overlap should be an integer >= 2 (samples).")
    max_lag = int(max_lag)

    best = None
    corr = -np.inf
    for lag in range(-max_lag, max_lag + 1):
        # Overlapping samples of x[n] and y[n + lag]
        n = min(x.size - max(0, -lag), y.size - max(0, lag))
        if n < min_overlap:
            continue
        xs = x[max(0, -lag):max(0, -lag) + n]
        ys = y[max(0, lag):max(0, lag) + n]

        # Correlation coefficient over the overlap, so short and long overlaps are comparable
        xs = xs - xs.mean()
        ys = ys - ys.mean()
        den = np.sqrt(np.sum(xs ** 2) * np.sum(ys ** 2))
        if not den > 0:
            continue  # a constant segment has no correlation
        r = np.sum(xs * ys) / den
        if r > corr:
            best = lag
            corr = r
    if best is None:
        raise ValueError("No lag in the range has enough overlapping samples on which both signals vary.")

    # x[n] matches y[n + lag]: a delayed y (lag > 0) is aligned by shifting x to the right
    front_x, front_y = max(0, best), max(0, -best)
    total = max(x.size + front_x, y.size + front_y)
    x_aligned = np.full(total, fill_value, dtype=float)
    y_aligned = np.full(total, fill_value, dtype=float)
    x_aligned[front_x:front_x + x.size] = x
    y_aligned[front_y:front_y + y.size] = y
    return x_aligned, y_aligned, best, float(min(max(corr, -1.0), 1.0))
