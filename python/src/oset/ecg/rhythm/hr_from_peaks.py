"""
hr_from_peaks - Average heart rate (beats per minute) from an R-peak impulse train.

Revision History:
    2009: First release
    2026: Renamed from HRCalculationFromPeaks; Python port

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def hr_from_peaks(peaks, fs, trim, method):
    """Average heart rate (beats per minute) from an R-peak impulse train.

    The RR intervals are the sample distances between consecutive ones of the impulse train.
    Their median, or their trimmed mean (the trim shortest and the trim longest intervals
    removed), gives a robust average beat period that a few missed or false R-peaks do not
    bias; the heart rate is 60*fs divided by that period. hr_calculation also detects the
    R-peaks.

    Parameters
    ----------
    peaks : array_like
        R-peak impulse train, a vector (any orientation) with nonzero values at the R-peaks,
        e.g. the first output of peak_det_local_search.
    fs : float
        Sampling frequency (Hz).
    trim : int
        Number of the shortest and of the longest RR intervals excluded from the trimmed mean
        (used by 'trmean' only; any value for 'median').
    method : {'median', 'trmean'}
        Median or trimmed-mean RR interval.

    Returns
    -------
    HR : float
        Heart rate (beats per minute), 60*fs divided by the median or trimmed-mean RR interval.

    Notes
    -----
    Fewer than two R-peaks, or a trim that removes all intervals, give NaN.

    Examples
    --------
    R-peaks every 60/72 s (72 BPM) at fs = 500 Hz:

    >>> import numpy as np
    >>> fs = 500.0
    >>> peaks = np.zeros(5000)
    >>> peaks[np.round(np.arange(0.4, 10, 60 / 72) * fs).astype(int)] = 1
    >>> round(float(hr_from_peaks(peaks, fs, 1, "trmean")), 6)
    72.0
    """
    # RR intervals (samples) between consecutive R-peaks
    D = np.diff(np.flatnonzero(np.asarray(peaks).ravel())).astype(float)
    if method == "median":
        return 60 * fs / np.median(D)
    if method == "trmean":
        # Drop the trim shortest and trim longest intervals (missed or false beats)
        D = np.sort(D)
        return 60 * fs / np.mean(D[trim:len(D) - trim])
    raise ValueError("unknown method")
