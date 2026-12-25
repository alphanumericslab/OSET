"""
sqi_hr_deviation - Signal quality index: deviation of the heart rate of the detected peaks from the
expected heart rate.

Revision History:
    2008: First release
    2026: Renamed from ChannelIndex8; calls peak_det_simple directly (the deprecated
          PeakDetection5 called it with the same arguments)
    2026: Python port (Reza Sameni)

Authors:
    Reza Sameni, 2008

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.peak_detection.peak_det_simple import peak_det_simple


def sqi_hr_deviation(x, ff, fs, th):
    """Deviation of the heart rate of the detected peaks from the expected heart rate.

    Positive and negative R peaks are both accepted by working on ``|x|``. The local maxima of
    ``|x|`` within a search window of about one expected beat period (peak_det_simple with the
    rate ``ff``) are kept when they exceed ``th`` times the channel maximum; their mean
    instantaneous rate, the mean of fs/RR over the RR intervals, is compared with ``ff``. The index
    is the absolute difference: a channel whose dominant peaks follow the expected heart rate
    scores near 0, while noise, missed or extra beats move it away. Smaller values indicate better
    channels. A channel with fewer than two peaks above the threshold has the index NaN.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    ff : float
        Expected heart rate (Hz).
    fs : float
        Sampling frequency (Hz).
    th : float
        Amplitude threshold of the peaks, relative to the channel maximum (0 to 1).

    Returns
    -------
    ind : ndarray
        Index of each channel (Hz).
    """
    x = np.abs(np.atleast_2d(np.asarray(x, dtype=float)))
    ind = np.zeros(x.shape[0])
    for i, xi in enumerate(x):
        # Local maxima of |x| about one beat apart, kept only above the amplitude threshold
        peaks = np.ravel(peak_det_simple(xi, ff / fs, 1, 0)[0])
        I = np.flatnonzero((peaks != 0) & (xi > th * np.max(xi)))
        # Mean instantaneous heart rate (Hz) against the expected rate; NaN without an RR interval
        with np.errstate(divide="ignore", invalid="ignore"):
            ind[i] = abs(np.mean(fs / np.diff(I)) - ff) if len(I) > 1 else np.nan
    return ind
