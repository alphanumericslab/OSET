"""
hr_smoother - Heart rate series smoothing: replaces outliers by the local median.

Revision History:
    2010: First release
    2026: Renamed from HRSmoother; Python port

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty


def hr_smoother(x, ExcludedHR, wlen, RefLevel=None):
    """Heart rate series smoothing: replaces outliers by the local median.

    Samples of a heart rate (or RR interval) series that deviate from a global reference level,
    by default the median of the whole series, by ExcludedHR or more are treated as outliers,
    typically caused by missed or false R-peaks. Each outlier is replaced by the median of the
    original series over +/-wlen samples around it (the window is shortened at the edges). The
    other samples are left unchanged. Since the medians are taken over the original series, the
    result does not depend on the order of replacement; wlen should be large enough for the
    outliers to be a minority within the window. hr_smoother_conditional instead compares each
    sample with its own local median, which follows slow heart rate trends.

    Parameters
    ----------
    x : array_like
        Heart rate series (vector, any orientation), e.g. beat-to-beat heart rate in BPM.
    ExcludedHR : float
        Deviation from the reference level at or beyond which a sample is replaced (same units
        as x).
    wlen : int
        Half-length of the median window (samples of x).
    RefLevel : float, optional
        Reference level (same units as x). Default (None or empty): median(x).

    Returns
    -------
    y : ndarray
        Smoothed heart rate series, same shape as x.

    Examples
    --------
    >>> import numpy as np
    >>> hr = np.full(60, 72.0)
    >>> hr[[10, 30]] = [140, 35]  # two spurious beats
    >>> hr_smoother(hr, 20, 3)[[10, 30]]  # both replaced by 72
    array([72., 72.])
    """
    x = np.asarray(x, dtype=float)
    shape = x.shape
    x = x.ravel()
    # Reference level: user-given or the median of the whole series
    med = np.median(x) if empty(RefLevel) else RefLevel
    n = len(x)
    # Outliers: samples at least ExcludedHR away from the reference level; each one is replaced
    # by the median of the original series around it
    y = x.copy()
    for i in np.flatnonzero(np.abs(x - med) >= ExcludedHR):
        y[i] = np.median(x[max(i - wlen, 0):min(i + wlen, n - 1) + 1])
    return y.reshape(shape)
