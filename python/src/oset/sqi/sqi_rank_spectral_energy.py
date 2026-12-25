"""
sqi_rank_spectral_energy - Channel ranking by the energy ratio in the 1-70 Hz band.

Most of the energy of the ECG lies between about 1 and 70 Hz, while baseline wander lies
below and muscle noise and high-frequency interference largely above. The index is the share
of the channel power in that band, and the channels are ranked by decreasing index; a channel
with a NaN index (e.g. an all-zero channel, 0/0) is ranked last.

Revision History:
    2020: First release
    2026: Renamed from SQI4; Python implementation (0-based channel numbers)
    2026: Channels with a NaN index (e.g. an all-zero channel, 0/0) are ranked last (MATLAB sort
        'descend' ranked them first)

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import cheb2ord, cheby2, zpk2sos

from oset._compat import filtfilt_sos


def sqi_rank_spectral_energy(x, fs):
    """Rank channels by decreasing output/input power ratio of a 1-70 Hz bandpass filter.

    Zero-phase (forward-backward) Chebyshev type II filter: pass band 1-70 Hz, stop bands below
    0.5 Hz and above 71 Hz, 1 dB pass-band ripple, 150 dB stop-band attenuation, the minimum
    order from cheb2ord, applied as second-order sections; the index is the ratio of the output
    and input powers.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples), in any amplitude unit (the index is a
        dimensionless power ratio).
    fs : float
        Sampling frequency (Hz), above 142 Hz (the upper stop-band edge, 71 Hz, must be below
        fs/2).

    Returns
    -------
    values : ndarray
        Index values of the channels (dimensionless), sorted (best first; NaN last).
    ranking : ndarray of int
        0-based channel numbers in the same order.

    Notes
    -----
    The narrow transition bands and the 150 dB attenuation give a very high filter order (e.g.
    108 at 1 kHz). Its poles computed by MATLAB and by SciPy differ by up to about 1e-3, and the
    power ratios by up to about 1%: channels with nearly equal indexes can swap in the ranking.
    The second-order-section filtfilt itself matches MATLAB (oset._compat.filtfilt_sos).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # Chebyshev type II bandpass of the ECG band, at the minimum order meeting the specification
    # (flat pass band, equiripple stop bands)
    fn = fs / 2
    ws = np.array([0.5, 71]) / fn
    n, _ = cheb2ord(np.array([1.0, 70]) / fn, ws, 1, 150)
    z, p, k = cheby2(n, 150, ws, btype="bandpass", output="zpk")  # MATLAB: the stop-band edges of cheb2ord
    sos = zpk2sos(z, p, k)  # second-order sections: numerically robust at this high order
    # Share of the channel power in the band (zero-phase filtering)
    ind = np.array([np.mean(filtfilt_sos(sos, 1.0, xc) ** 2) / np.mean(xc ** 2) for xc in x])
    # Decreasing index, ties in channel order; a NaN index (e.g. of a dead channel) is ranked last
    ranking = np.argsort(-ind, kind="stable")
    return ind[ranking], ranking
