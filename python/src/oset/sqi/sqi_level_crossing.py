"""
sqi_level_crossing - Signal quality index based on the percentage of samples within the lower
and upper thresholds.

For each channel, the index is the percentage of samples x with th1 <= x <= th2 (bounds
included). With thresholds set around the expected amplitude range of the signal (e.g. a few
standard deviations or the physiological range of the ECG), a channel with spikes, clipping or
large baseline excursions has fewer samples inside the band; with thresholds set around the
isoelectric level, the index measures how much of the record is close to the baseline. The
channels are then ranked by the index.

Revision History:
    2008: First release
    2023: Renamed from deprecated version ChannelIndex0 and added sorting mode
    2026: Python implementation

Authors:
    Reza Sameni, 2008-2023

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import sort_rank
from oset.sqi._common import as_matrix, check_ranking_mode


def sqi_level_crossing(x, th1, th2, ranking_mode=None):
    """Percentage of samples within [th1, th2], per channel.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit, the unit of th1 and th2); a
        1-D array is one channel.
    th1, th2 : array_like
        Lower and upper threshold of each channel (one value per channel), in the unit of x.
    ranking_mode : {'ascend', 'descend'}, optional
        Sorting order of the ranking. Default 'ascend'.

    Returns
    -------
    index : ndarray
        Signal quality index of each channel (percent).
    rank : ndarray of int
        0-based channel indexes sorted by index in ranking_mode order.
    """
    ranking_mode = check_ranking_mode(ranking_mode, "ascend")
    x = as_matrix(x)
    th1 = np.ravel(th1)
    th2 = np.ravel(th2)
    # Samples within [th1, th2] (bounds included), as a percentage of the record
    index = np.array([100.0 * np.count_nonzero((x[i] >= th1[i]) & (x[i] <= th2[i])) / x.shape[1]
                      for i in range(x.shape[0])])
    return index, sort_rank(index, ranking_mode)
