"""
sqi_rank_power_variability - Channel ranking by the variability of the local power.

Revision History:
    2020: First release
    2026: Renamed from SQI5
    2026: Python port (Reza Sameni; 0-based channel numbers)
    2026 (v5.1.0): A channel without energy (all zeros) or with a NaN sample gets the index NaN
          and is ranked last (MATLAB ranked a NaN index first)

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import movmean


def sqi_rank_power_variability(x, winLen):
    """Channel ranking by the variability of the local power.

    The local power of each channel is the centered moving average of x^2 over ``winLen`` samples
    (movmean, as MATLAB); the index is its variance over the record. With a window shorter than a
    beat, a channel carrying the ECG has its power concentrated in the QRS complexes, hence a
    strongly fluctuating local power and a large index, whereas stationary noise gives a nearly
    constant local power. Channels are ranked by decreasing index (best first). The index scales
    with the fourth power of the channel amplitude, so the channels should have a common scale
    (e.g. the normalized components of an ICA such as JADE). A channel whose index is undefined (a
    channel without energy, i.e. all zeros, or containing a NaN sample) gets NaN and is ranked
    last.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit, the same for all channels); a
        1-D array is one channel.
    winLen : int
        Moving average window length (samples).

    Returns
    -------
    values : ndarray
        Index values of the channels, sorted (best first; NaN last): the variance of the local power, in
        (units of x)^4.
    ranking : ndarray of int
        0-based channel numbers in the same order.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # Variance of the local power of each channel
    ind = np.array([np.var(np.ravel(movmean(xc ** 2, winLen)), ddof=1) for xc in x])
    # A dead channel (no energy) or a NaN sample: the index is undefined
    ind[~(np.sum(x ** 2, axis=1) > 0)] = np.nan
    # Decreasing index; ties keep the channel order, as MATLAB sort; NaN last
    ranking = np.argsort(-ind, kind="stable")
    return ind[ranking], ranking
