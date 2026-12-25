"""
sqi_fetal_band_energy - Signal quality index: percentage of the channel energy in the fetal ECG
frequency band.

Revision History:
    2008: First release
    2026: Renamed from ChannelIndex1; the filter is shipped with the function; the unused
          ranking mode argument removed
    2026: Python port (Reza Sameni)
    2026: Design sampling rate of the filter documented as 1 kHz (inferred from
          its legacy use at fs = 1000 Hz); the filter record stores fs = 1000.
    2026: Required sampling frequency fs (2nd input, Hz): x is resampled to 1000 Hz, the design
          rate of the filter, before filtering (it was filtered at its own rate, without fs);
          fs = 1000 gives the former index.

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import scipy.io as sio
from scipy.signal import lfilter

from oset._compat import rat, resample

_FILTER = Path(__file__).resolve().parents[1] / "data" / "sqi_fetal_band_filter.mat"
FILTER_FS = 1000.0  # design sampling rate of the fixed fetal-band FIR filter (Hz)


def sqi_fetal_band_energy(x, fs):
    """Percentage of each channel's variance in the output of a fixed fetal-ECG-band FIR filter.

    Each channel is filtered by a fixed FIR bandpass filter of the fetal ECG band (190 taps,
    designed from Coiflet wavelet decomposition bands; oset/data/sqi_fetal_band_filter.mat) and
    the index is the percentage of the channel variance found in the filter output. In
    multichannel abdominal recordings, channels with a higher index are more likely to carry the
    fetal ECG. The filter was designed for a sampling rate of 1000 Hz: its -3 dB passband is 8.6
    to 61.4 Hz (peak gain 1.07 at 57 Hz). Every channel is therefore first resampled from fs to
    1000 Hz, so that the band is the same in Hz at any fs: ``oset._compat.resample(x, p, q)``
    with ``p, q = rat(1000 / fs)``, the filter of MATLAB's resample (Kaiser windowed
    least-squares anti-aliasing filter, n = 10, beta = 5), so that MATLAB and Python give the
    same index. At fs = 1000 Hz no resampling is done. The former behaviour (the filter applied
    at the rate of x, so that its band in Hz scaled by fs/1000) is that of fs = 1000 for any x.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples); a 1-D array is one channel. Any amplitude
        unit (the index is a ratio).
    fs : float
        Sampling frequency of x (Hz; required, positive). x is resampled to 1000 Hz, the design
        rate of the filter, unless fs = 1000.

    Returns
    -------
    ind : ndarray
        Index of each channel (percent).
    """
    if fs is None or np.size(fs) != 1 or not np.isfinite(float(fs)) or float(fs) <= 0:
        raise ValueError("fs (the sampling frequency of x, in Hz) is required and must be a positive finite scalar")
    fs = float(fs)
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if fs != FILTER_FS:
        # To the design rate of the filter; the rational ratio p/q lets fs be any value
        x = resample(x, *rat(FILTER_FS / fs))
    # Share of each channel's variance that passes the fixed fetal-band filter
    num = sio.loadmat(_FILTER)["data"].ravel()
    return np.array([100 * np.var(lfilter(num, 1, xi), ddof=1) / np.var(xi, ddof=1) for xi in x])
