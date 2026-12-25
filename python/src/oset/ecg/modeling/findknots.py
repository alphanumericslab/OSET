"""
findknots - Knots of an ECG segment for spline or polynomial fitting.

Revision History:
    2021: First release.
    2022: Optional input nknots; unnecessary inputs (depth and threshold) removed; adjacent
        knots (one sample apart) fixed; line slope formula modified; value and Euclidean
        distances added.
    2026: Python port (0-based knot indexes).
    2026: An unknown dist raises a ValueError (it selected the value distance).
    2026: Default dist 'Value' (was 'Euclidean'): the vertical distance does not depend on the
        amplitude unit, so the knots of x in mV and in uV are the same; 'Euclidean' stays
        available.

Authors:
    Davood Fattahi, 2021-2022
    Reza Sameni, 2026: Python port

Reference:
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022,
    doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _nanmax(v):
    """MATLAB [m, i] = max(v): NaNs ignored, first index of the maximum (0-based).

    An all-NaN vector gives (NaN, 0), as MATLAB returns NaN at the first index.
    """
    v = np.asarray(v, dtype=float)
    if np.all(np.isnan(v)):
        return np.nan, 0
    i = int(np.nanargmax(v))
    return v[i], i


def findknots(x, nknots, dist=None):
    """Knots of an ECG segment for spline or polynomial fitting.

    Greedy piecewise-linear approximation: the first and last samples are the initial knots; at
    each step, the sample farthest from the polyline through the current knots (the straight
    line joining the two knots of its interval) becomes a new knot and splits that interval.
    The step is repeated until nknots knots are found. The knots fall on the turning points of
    the waveform (wave peaks, onsets and ends), which makes them good breakpoints or initial
    values for spline, polynomial or Gaussian-kernel fits of ECG waves (e.g. for QT-interval
    estimation).

    The distance of a sample to the chord of its interval is either the perpendicular
    (Euclidean) distance in the (sample index, amplitude) plane or the vertical (value)
    distance. Within one interval both select the same sample (the perpendicular distance is
    the vertical one divided by sqrt(1 + m^2), m the chord slope); they differ in which interval
    is split. The value distance (default) scales with x, so the knots do not depend on the
    amplitude unit or on an added straight line. The Euclidean distance mixes sample indexes
    with amplitude units: it gives the same knots as the value distance when the slopes are
    small (|m| << 1 per sample, e.g. an ECG in mV), but other knots for the same ECG in uV.

    Parameters
    ----------
    x : array_like
        ECG segment (vector, any orientation), in any amplitude unit.
    nknots : int
        Number of knots, including the two end samples (>= 3).
    dist : {'Euclidean', 'Value'}, optional
        Distance to the polyline: 'Value' (vertical distance, default, also for None) or
        'Euclidean' (perpendicular distance in the (sample index, amplitude) plane, which depends
        on the amplitude unit; the default before 2026).

    Returns
    -------
    k : ndarray of int
        Knot positions, sorted 0-based sample indexes.

    Notes
    -----
    - Repeated knots are merged, so fewer than nknots knots are returned when the segment is
      already exactly piecewise linear with fewer breakpoints (e.g. a constant or a straight
      line).
    - Any dist other than None, 'Euclidean' or 'Value' raises a ValueError.

    References
    ----------
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022.

    Examples
    --------
    Five knots on a synthetic beat (P, QRS and T kernels, 500 Hz):

    >>> import numpy as np
    >>> from oset.ecg.modeling.gaus_val import gaus_val
    >>> t = np.arange(400) / 500
    >>> x = gaus_val(t, [0.1, 0.02, 0.2, 1, 0.01, 0.35, 0.3, 0.04, 0.6])
    >>> k = findknots(x, 5)
    """
    if dist not in (None, "Euclidean", "Value"):
        raise ValueError("findknots: dist must be 'Euclidean' or 'Value'.")
    euclid = dist == "Euclidean"  # default: the value distance, independent of the amplitude unit
    if nknots < 3:
        raise ValueError("Number of knots should be greater than 2.")
    x = np.asarray(x, dtype=float).ravel()
    # Each row of k is an interval [first, last] between consecutive knots (1-based sample
    # numbers, as in MATLAB); the whole segment is the first interval
    k = np.full((nknots - 1, 2), np.nan)
    k[0] = [1, len(x)]  # MATLAB sample numbers
    # Each step splits one interval, adding one knot
    for j in range(1, nknots - 1):
        M = np.full(j, np.nan)
        I = np.zeros(j, dtype=int)
        tts = []
        # Farthest sample from the chord in every current interval
        for i in range(j):
            tt = np.arange(int(k[i, 0]), int(k[i, 1]) + 1)
            tts.append(tt)
            s = x[tt - 1]
            with np.errstate(invalid="ignore", divide="ignore"):
                if euclid:
                    # Perpendicular distance to the line through the interval ends (a one-sample
                    # interval gives 0/0 = NaN and is ignored by _nanmax)
                    m = (s[-1] - s[0]) / (tt[-1] - tt[0])
                    d = np.abs((-m * tt + s) + m * tt[0] - s[0]) / np.sqrt(m**2 + 1)
                else:
                    # Vertical distance to the linear interpolation of the interval ends
                    line = s[0] + np.arange(len(s)) * ((s[-1] - s[0]) / (len(s) - 1))
                    d = np.abs(s - line)
            M[i], I[i] = _nanmax(d)
        # Split the interval with the largest deviation at its farthest sample
        _, ii = _nanmax(M)
        k[j, 0] = tts[ii][I[ii]]
        k[j, 1] = k[ii, 1]
        k[ii, 1] = tts[ii][I[ii]]
    # Knots are the interval ends; shared ends and repeated knots are merged
    return np.unique(k[~np.isnan(k)]).astype(int) - 1
