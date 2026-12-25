"""
sqi_power_fluctuation - Signal quality index based on the fluctuation of the signal power over a
sliding window.

The power envelope of each channel is y = sqrt of the causal moving average of x^2 over w
samples (the local RMS, delayed by about w/2 samples). The index is
100 std(y) / sqrt(sum(x^2)), the fluctuation of the local RMS relative to the total energy of
the channel. Transient bursts (motion artifact, electrode pops, intermittent contact) make the
envelope fluctuate and raise the index, while a stationary channel has a nearly constant
envelope when w spans at least one beat. The normalization by the energy (not the RMS) makes
the index scale as one over the square root of the record length, so channels are compared on
records of equal length. The channels are then ranked by the index.

Revision History:
    2008: First release
    2023: Renamed from deprecated version ChannelIndex2 and added sorting mode
    2026: Python implementation

Authors:
    Reza Sameni, 2008-2023

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

from oset._compat import mround, sort_rank, std
from oset.sqi._common import as_matrix, check_ranking_mode


def sqi_power_fluctuation(x, w, ranking_mode=None, plot_mode=None):
    """Power envelope fluctuation index per channel.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit); a 1-D array is one channel.
    w : int
        Sliding window length (samples; rounded to an integer).
    ranking_mode : {'ascend', 'descend'}, optional
        Sorting order of the ranking. Default 'ascend'.
    plot_mode : {0, 1}, optional
        Plot each channel with its power envelope. Default 0.

    Returns
    -------
    index : ndarray
        Signal quality index of each channel (dimensionless, x 100): 100*std(y)/sqrt(sum(x**2)),
        the SD of the local RMS over the root total energy, so it scales with 1/sqrt(number of
        samples).
    rank : ndarray of int
        0-based channel indexes sorted by index in ranking_mode order.
    y : ndarray
        Power envelope (local RMS) of each channel (channels x samples; units of x).
    """
    ranking_mode = check_ranking_mode(ranking_mode, "ascend")
    if plot_mode is None:
        plot_mode = 0
    elif plot_mode not in (0, 1):
        raise ValueError("plot_sqi flag may only be 0 or 1.")
    x = as_matrix(x)
    wlen = int(mround(w))
    y = np.zeros_like(x)
    index = np.zeros(x.shape[0])
    for i in range(x.shape[0]):
        # Local RMS: causal moving average of the instantaneous power over wlen samples (the
        # first wlen - 1 samples ramp up from a zero initial state)
        power = x[i] ** 2
        y[i] = np.sqrt(lfilter(np.ones(wlen), [wlen], power))
        # Fluctuation of the local RMS, relative to the total channel energy
        index[i] = 100.0 * std(y[i]) / np.sqrt(np.sum(power))
        if plot_mode:
            plt.figure()
            plt.plot(x[i])
            plt.plot(y[i], "r")
            plt.grid(True)
    return index, sort_rank(index, ranking_mode), y
