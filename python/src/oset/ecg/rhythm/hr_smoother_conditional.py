"""
hr_smoother_conditional - Conditional heart rate series smoothing: replaces the samples that deviate
from their local median by the local median (or NaN).

Revision History:
    2010: First release
    2019: Code simplification
    2026: Renamed from HRSmoother2; Python port

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty


def hr_smoother_conditional(x, FilterHR, wlen, mode=None):
    """Conditional heart rate series smoothing: replaces the samples that deviate from their local
    median by the local median (or NaN).

    A running median of the heart rate (or RR interval) series over +/-wlen samples (shortened
    at the edges) gives a local reference that follows slow heart rate changes but ignores
    isolated spikes from missed or false R-peaks. Samples whose absolute deviation from their
    local median is FilterHR or more are outliers: they are replaced by the local median
    ('normal' mode), or set to NaN ('nan' mode) to be discarded or interpolated later. The other
    samples are left unchanged. Unlike hr_smoother, which compares all samples with one global
    reference level, the test is local and suits non-stationary rhythms (e.g. exercise).

    Parameters
    ----------
    x : array_like
        Heart rate series (vector, any orientation), e.g. beat-to-beat heart rate in BPM.
    FilterHR : float
        Deviation from the local median at or beyond which a sample is replaced (same units as
        x).
    wlen : int
        Half-length of the median window (samples of x).
    mode : {'normal', 'nan'}, optional
        Replace the outliers by the local median ('normal', default) or by NaN. Any other value
        leaves x unchanged.

    Returns
    -------
    y : ndarray
        Smoothed heart rate series (1-D; same units as x).

    Examples
    --------
    >>> import numpy as np
    >>> hr = np.full(60, 72.0)
    >>> hr[[10, 30]] = [140, 35]  # two spurious beats
    >>> hr_smoother_conditional(hr, 20, 3)[[10, 30]]  # both replaced by 72
    array([72., 72.])
    >>> hr_smoother_conditional(hr, 20, 3, "nan")[[10, 30]]  # both set to NaN
    array([nan, nan])
    """
    x = np.asarray(x, dtype=float).ravel()
    mode = "normal" if empty(mode) else mode
    # Running median over +/-wlen samples: the local reference level
    n = len(x)
    x_med = np.array([np.median(x[max(j - wlen, 0):min(j + wlen, n - 1) + 1]) for j in range(n)])
    # Outliers: samples at least FilterHR away from their local median
    y = x.copy()
    bad = np.abs(x - x_med) >= FilterHR
    if mode == "normal":
        y[bad] = x_med[bad]
    elif mode == "nan":
        y[bad] = np.nan
    return y
