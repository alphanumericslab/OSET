"""
sqi_power_deviation - Signal quality index: deviation of the local power envelope of each
normalized channel.

Revision History:
    2008: First release
    2026: Renamed from ChannelIndex3; documented; the unused DFT bin and length inputs removed
    2026: Python port (Reza Sameni)
    2026 (v5.1.0): Help: a large index is described as a property of the envelope (QRS complexes or
        transient artifacts), not as a quality criterion.

Authors:
    Reza Sameni, 2008

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround


def sqi_power_deviation(x, w):
    """Deviation of the local power envelope of each normalized channel.

    Each channel is normalized (zero mean, unit variance) and its power envelope is the square
    root of the moving average of x^2 over ``w`` samples (a causal rectangular window). The index
    is the standard deviation of this envelope, a measure of the nonstationarity of the channel
    power at the scale of ``w``. The ECG concentrates its energy in the QRS complexes. For windows
    shorter than a beat (e.g. w = 0.2*fs), prominent QRS complexes can produce large fluctuations of
    the RMS envelope and a large index, whereas stationary noise gives a nearly constant envelope.
    Transient artifacts can also increase this index, so a large value alone does not identify a
    clean ECG.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: each channel is standardized
        first); a 1-D array is one channel.
    w : float
        Power envelope window length (samples; rounded to an integer).

    Returns
    -------
    ind : ndarray
        Index of each channel (dimensionless).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # Zero mean and unit variance per channel, so that the index compares envelope shapes, not gains
    x = (x - x.mean(axis=1, keepdims=True)) / np.std(x, axis=1, ddof=1, keepdims=True)
    w = int(mround(w))
    # Power envelope: square root of the moving average of x^2 over w samples
    u = np.sqrt(lfilter(np.ones(w), w, x ** 2, axis=1))
    return np.std(u, axis=1, ddof=1)
