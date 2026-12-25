"""
sqi_zero_crossing - Signal quality index based on the percentage of zero-crossings.

For each channel (by default after its mean is removed), the index is the percentage of
consecutive sample pairs whose product is not positive, x[n] x[n+1] <= 0, i.e. the
zero-crossing rate over the L2 - 1 pairs. A sample exactly at zero counts in both pairs that
include it. The ECG crosses its mean only a few times per beat, while broadband noise (muscle
artifact, high-frequency interference) crosses it at a rate set by its bandwidth: a high
zero-crossing rate flags a noisy channel. The channels are then ranked by the index.

Revision History:
    2008: First release
    2023: Renamed from deprecated version ChannelIndex5 and added sorting mode
    2026: Python implementation

Authors:
    Reza Sameni, 2008-2023

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import sort_rank
from oset.sqi._common import as_matrix, check_ranking_mode


def sqi_zero_crossing(x, remove_mean=None, ranking_mode=None):
    """Percentage of zero-crossings per channel.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    remove_mean : {0, 1}, optional
        Remove the mean of each channel before counting. Default 1.
    ranking_mode : {'ascend', 'descend'}, optional
        Sorting order of the ranking. Default 'ascend'.

    Returns
    -------
    index : ndarray
        Signal quality index of each channel (percent).
    rank : ndarray of int
        0-based channel indexes sorted by index in ranking_mode order.
    """
    if remove_mean is None:
        remove_mean = 1
    elif remove_mean not in (0, 1):
        raise ValueError("'remove_mean' should be 0 or 1")
    ranking_mode = check_ranking_mode(ranking_mode, "ascend")
    x = as_matrix(x)
    L2 = x.shape[1]
    index = np.zeros(x.shape[0])
    for i in range(x.shape[0]):
        xi = x[i] - np.mean(x[i]) if remove_mean else x[i]
        # A non-positive product of consecutive samples marks a sign change (or a zero sample);
        # the rate is over the L2 - 1 sample pairs
        index[i] = 100.0 * np.count_nonzero(xi[:-1] * xi[1:] <= 0) / (L2 - 1)
    return index, sort_rank(index, ranking_mode)
