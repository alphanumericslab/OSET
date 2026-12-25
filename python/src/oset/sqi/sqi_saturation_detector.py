"""
sqi_saturation_detector - Signal quality index based on saturation detection.

A channel clipped by the amplifier or the analog-to-digital converter piles its samples up
at the rail values, which puts more samples in the outermost bins of its amplitude histogram
than a smooth distribution would. For each channel, the histogram of the samples is computed
over `bins` equal-width bins (MATLAB histcounts). If the count of the first bin exceeds the
median count of the next `edge_bins_to_average` bins, or the count of the last bin exceeds
the median of the `edge_bins_to_average` bins before it, the index is the percentage of
samples in the first and last bins together; otherwise it is 0. The channels are then ranked
by the index (0 = no saturation detected).

Revision History:
    2023: First release
    2026: Python implementation

Authors:
    Reza Sameni, 2023

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import histcounts, sort_rank
from oset.sqi._common import as_matrix, check_ranking_mode


def sqi_saturation_detector(x, bins=None, ranking_mode=None, edge_bins_to_average=None):
    """Saturation index per channel.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    bins : int, optional
        Number of histogram bins (MATLAB histcounts bin edges). Default min(100, samples).
    ranking_mode : {'ascend', 'descend'}, optional
        Sorting order of the ranking. Default 'ascend'.
    edge_bins_to_average : int, optional
        Number of bins next to each edge bin (excluding the edge bin itself) whose median count
        is the reference. Default 5.

    Returns
    -------
    index : ndarray
        Signal quality index of each channel (percent; 0 when no saturation is detected).
    rank : ndarray of int
        0-based channel indexes sorted by index in ranking_mode order.

    Examples
    --------
    Unsaturated Gaussian noise gives 0 or a few hundredths of a percent (a sparse tail can trip
    the test with one or two samples); clipped at +1, about 17%: the 16% of samples clipped at 1
    plus the samples just below 1 that share the last bin.

    >>> index, rank = sqi_saturation_detector(np.random.randn(10, 10000))  # unsaturated
    >>> index, rank = sqi_saturation_detector(np.minimum(np.random.randn(10, 10000), 1))  # saturated
    """
    x = as_matrix(x)
    if bins is None:
        bins = min(100, x.shape[1])
    ranking_mode = check_ranking_mode(ranking_mode, "ascend")
    e = 5 if edge_bins_to_average is None else int(edge_bins_to_average)
    index = np.zeros(x.shape[0])
    for i in range(x.shape[0]):
        counts, _ = histcounts(x[i], bins)
        # Saturation piles samples up in an edge bin: compare each edge bin with the median of
        # its edge_bins_to_average inner neighbours
        if counts[0] > np.median(counts[1:1 + e]) or counts[-1] > np.median(counts[-e - 1:-1]):
            # Index: percentage of samples in the two edge bins
            index[i] = 100.0 * (counts[0] + counts[-1]) / x.shape[1]
    return index, sort_rank(index, ranking_mode)
