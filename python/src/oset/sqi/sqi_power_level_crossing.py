"""
sqi_power_level_crossing - Signal quality index: number of level crossings of the power
envelope of each channel.

Revision History:
    2008: First release
    2023: Replaced deprecated version ChannelIndex7
    2026: Documented; th is a fraction of the envelope maximum (the help said a percentage)
    2026: Python port (Reza Sameni)

Authors:
    Reza Sameni, 2008-2023

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround, sort_rank
from oset.sqi._common import as_matrix, check_ranking_mode


def sqi_power_level_crossing(x, w, th, ranking_mode=None, normalize=None):
    """Number of level crossings of the power envelope of each channel.

    The power envelope of each channel is the square root of the moving average of x^2 over
    ``w`` samples (a causal rectangular window). It is offset by ``th`` times its maximum, and the
    index counts the sign changes of the offset envelope, i.e. the times the envelope crosses the
    level th*max (a product of consecutive samples <= 0, so a sample exactly on the level counts).
    With a window shorter than a beat, a clean ECG channel crosses the level about twice per beat,
    at each QRS complex; noise, artifacts and spurious peaks change that count, and a single large
    artifact that sets the maximum lowers it. With ``normalize`` = 1 the count is given as a
    percentage of the number of samples, so that segments of different lengths compare.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit); a 1-D array is one channel.
    w : float
        Moving average window of the power envelope (samples; rounded to an integer).
    th : float
        Crossing level, as a fraction (dimensionless) of the maximum of the power envelope (the
        local RMS), e.g. 0.5.
    ranking_mode : {'ascend', 'descend'}, optional
        Order of ``rank``. Default 'ascend'.
    normalize : {0, 1}, optional
        1 returns the crossings as a percentage of the samples, 0 their number. Default 1.

    Returns
    -------
    index : ndarray
        Level crossings of each channel (percent of the samples, or count).
    rank : ndarray of int
        0-based channel numbers sorted by index in ``ranking_mode``.
    yy : ndarray
        Power envelopes (local RMS, the square root of the moving average of x**2) offset by the
        level (channels x samples; units of x).
    """
    ranking_mode = check_ranking_mode(ranking_mode, "ascend")
    if normalize is None:
        normalize = 1
    x = as_matrix(x)
    wlen = int(mround(w))
    yy = np.zeros_like(x)
    index = np.zeros(x.shape[0])
    for i in range(x.shape[0]):
        # Power envelope: square root of the moving average of x^2 over w samples
        s = np.sqrt(lfilter(np.ones(wlen), [wlen], x[i] ** 2))
        # Offset by the level, so that level crossings become zero crossings
        y = s - np.max(s) * th
        yy[i] = y
        # Sign changes between consecutive samples (a sample on the level counts)
        n = np.count_nonzero(y[:-1] * y[1:] <= 0)
        index[i] = 100.0 * n / x.shape[1] if normalize else n
    # Rank the channels by their index
    return index, sort_rank(index, ranking_mode), yy
