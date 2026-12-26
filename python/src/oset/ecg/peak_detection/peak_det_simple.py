"""
peak_det_simple - R-peak detection by a fixed-width sliding-window extremum search.

Revision History:
    2006: First release
    2023: Replaced deprecated version PeakDetection
    2023: Added mode = 2 to automatically detect sign
    2023: A window that is identically zero gives no peak (avoids trivial all-zero peaks)
    2026: The edge search windows are clipped to the signal length (signals shorter than
        2*floor(0.5/ff) + 1 samples gave an index error)
    2026: Python version rewritten from the MATLAB code.
    2026 (v5.1.0): The half window floor(0.5/ff) was one sample short when 0.5/ff is a whole number
        up to round-off (e.g. ff = 1/186 gave 92 instead of 93, about 3 % of the rates 1/w); it is
        now floor(0.5/ff + 1e-9), as in peak_det_adaptive_hr.

Authors:
    Reza Sameni, Davood Fattahi, 2006-2023
    Reza Sameni, 2026: update

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _search_window(j, rng, n):
    """Search window of sample j (MATLAB sample number, 1..n) as a 0-based slice.

    The window j - rng : j + rng when it fits inside the record; otherwise the window is
    shifted inside the record: the last 2*rng + 1 samples or the first 2*rng samples, both
    clipped to the record length.
    """
    if rng < j < n - rng:
        return slice(j - rng - 1, j + rng)
    if j > rng:
        return slice(max(1, n - 2 * rng) - 1, n)
    return slice(0, min(n, 2 * rng))


def peak_det_simple(x, ff, flag, omit_close_peaks=None):
    """R-peak detection by a fixed-width sliding-window extremum search.

    Marks as a peak every sample that is the maximum (or minimum) of ``x``
    within a window centered on it. The half window is half the expected beat
    period, ``rng = floor(0.5/ff)`` samples (a whole number up to round-off is
    kept: ``ff = 1/186`` gives 93), so the window spans about one beat
    and only the dominant extremum of each beat (normally the R-wave) is kept.
    Near the record edges, where a centered window does not fit, the extremum
    is searched over the first ``2*rng`` or the last ``2*rng + 1`` samples
    (clipped to the record). A window that is identically zero gives no peak.
    Both the maxima and the minima are found; ``flag`` selects which train is
    returned, or selects it automatically as the polarity whose extrema have
    the larger absolute median amplitude.

    Parameters
    ----------
    x : array_like
        ECG signal, 1-D (any orientation) of length N, baseline wander removed (any
        amplitude unit: the thresholds are relative).
    ff : float
        Approximate heart rate normalized by the sampling frequency, i.e.
        ``HR/fs`` with HR in Hz (beats per sample, e.g. ``1.2/1000``).
    flag : int
        1 to detect positive peaks, 0 for negative peaks (nadirs), 2 to select
        the polarity whose extrema have the larger absolute median amplitude.
    omit_close_peaks : bool, optional
        If True, remove the earlier peak of each pair of successive peaks
        closer than ``rng`` samples. Default is False (all peaks kept).

    Returns
    -------
    peaks : ndarray
        Binary impulse train of the detected R-peaks, length N.
    peak_indexes : ndarray of int
        0-based sample indexes of the detected R-peaks.

    Notes
    -----
    Two peaks closer than ``rng`` samples cannot both be the maximum of their
    windows (unless equal), so beats faster than about twice the expected rate
    are missed. For beat periods much longer than ``1/ff``, secondary extrema
    between beats (e.g. large T-waves) may also be detected. A sample is a
    peak if it equals the window extremum, so a flat (saturated) top can give
    several adjacent peaks. Remove the baseline wander before detection.

    Examples
    --------
    R-peaks of a baseline-corrected ECG sampled at 1 kHz, heart rate ~1.2 Hz:

    >>> peaks, idx = peak_det_simple(ecg, 1.2 / 1000, 1)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()

    # Default values of the optional arguments
    if omit_close_peaks is None:
        omit_close_peaks = False

    n = x.size

    # Half window: half the expected beat period, in samples
    # (the tolerance keeps a value that is a whole number up to round-off, e.g. 0.5/(1/186))
    rng = int(np.floor(0.5 / ff + 1e-9))

    # Maxima and minima (nadirs): samples equal to the largest (smallest) value of the window
    # around them; an all-zero window gives no peak
    peaks = np.zeros(n)
    nadirs = np.zeros(n)
    for j in range(1, n + 1):
        w = x[_search_window(j, rng, n)]
        if not np.any(w):
            continue
        if np.max(w) == x[j - 1]:
            peaks[j - 1] = 1
        if np.min(w) == x[j - 1]:
            nadirs[j - 1] = 1

    # Polarity of the returned train
    if flag == 0:
        # Negative peaks explicitly requested
        peaks = nadirs
    elif flag == 2 and abs(np.median(x[peaks == 1])) < abs(np.median(x[nadirs == 1])):
        # Automatic: the polarity whose extrema have the larger absolute median amplitude is
        # taken as the R-wave polarity
        peaks = nadirs

    # Optionally remove the earlier peak of each pair closer than rng samples
    if omit_close_peaks:
        idx = np.flatnonzero(peaks)
        d = np.diff(idx)
        peaks[idx[:-1][d < rng]] = 0

    peak_indexes = np.flatnonzero(peaks)
    return peaks, peak_indexes
