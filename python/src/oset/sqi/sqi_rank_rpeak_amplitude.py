"""
sqi_rank_rpeak_amplitude - Channel ranking by R-peak amplitude constancy: variance of the
amplitudes at the R-peaks.

Revision History:
    2020: First release
    2026: Renamed from SQI2
    2026: Python port (Reza Sameni; 0-based channel numbers)
    2026: A channel with fewer than two R peaks has the index NaN and is ranked last (a single
        peak gave the variance 0, ranked first)
    2026 (v5.1.0): A channel without energy (all zeros) or with a NaN sample gets the index NaN
        and is ranked last (an all-zero channel had the variance 0 and was ranked best)

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def sqi_rank_rpeak_amplitude(x, peaks):
    """Channel ranking by R-peak amplitude constancy: variance of the amplitudes at the R-peaks.

    The index of each channel is the variance of its samples at its own R peaks. In a channel
    dominated by the ECG the R-peak amplitude is nearly constant from beat to beat, whereas noise,
    artifacts and false or missed detections make it vary. Channels are ranked by increasing index
    (best first). The variance is in squared signal units, so the channels should have a common
    scale (e.g. the normalized components of an ICA such as JADE). A channel with fewer than two R
    peaks has the index NaN (the sample variance needs two values) and is ranked last, and so
    does a channel without energy (all zeros) or containing a NaN sample.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples), in any amplitude unit common to all channels;
        a 1-D array is one channel.
    peaks : list of array_like
        R-peak impulse train of each channel (one entry per channel; nonzero samples are R peaks).

    Returns
    -------
    values : ndarray
        Index values of the channels, in squared units of x, sorted (best first, NaN last).
    ranking : ndarray of int
        0-based channel numbers in the same order.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # Variance of the samples of each channel at its own R peaks (NaN for fewer than two peaks:
    # the sample variance needs two values)
    ind = np.full(x.shape[0], np.nan)
    for ch, xc in enumerate(x):
        k = np.flatnonzero(np.ravel(peaks[ch]))
        # (also NaN for a dead channel or a NaN sample: a variance of 0 would rank it best)
        if k.size >= 2 and np.sum(xc ** 2) > 0:
            ind[ch] = np.var(xc[k], ddof=1)
    # Increasing index; ties keep the channel order and NaN goes last, as MATLAB sort
    ranking = np.argsort(ind, kind="stable")
    return ind[ranking], ranking
