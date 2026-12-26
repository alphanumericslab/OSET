"""
sqi_periodic_noise_detector - Signal quality index: detection of channels saturated or modulated
by a periodic (sine or square wave) interference.

A channel dominated by a periodic interference (a sine or square wave, or a saturation that
toggles periodically) has an autocorrelation with peaks at exactly regular lags, whereas the
ECG (whose RR intervals vary) and broadband noise give less regularly spaced peaks. For each
channel, the unbiased autocorrelation (divided by the number of overlapping samples at each
lag) is computed, its positive peaks are detected (peak_det_local_search at the rate f0) over
the central lags, from about -T/2 to +T/2 for T samples (where enough samples overlap for a
reliable estimate), and the index is the standard deviation of the spacing of these peaks in
seconds.

Revision History:
    2013: First release
    2026: Renamed from ChannelIndex11; Python implementation
    2026 (v5.1.0): Help: the returned value with no spacing (NaN) and with one spacing (0 by
        convention) is stated; 0.05 s is an example of a threshold.

Authors:
    Reza Sameni, 2013

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search


def sqi_periodic_noise_detector(x, fs, f0):
    """Standard deviation (s) of the autocorrelation peak spacing of each channel.

    Periodic interference gives regularly spaced autocorrelation peaks: the smaller the index,
    the more regular the peaks and the more likely the channel is corrupted by periodic noise (0.05
    s is an example of a threshold, not a validated value: set it for your data). A small index
    needs enough peaks to mean anything: with no spacing (fewer than two peaks) the function returns
    NaN, and with one spacing (two peaks) it returns zero by convention, although a single spacing
    cannot establish regularity.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: ind does not depend on it).
    fs : float
        Sampling frequency (Hz).
    f0 : float
        Approximate frequency of the periodic interference (Hz), e.g. 4.

    Returns
    -------
    ind : ndarray
        Index of each channel (seconds); NaN with fewer than two peaks (no spacing) and 0 with two
        peaks (one spacing, by convention: one spacing cannot establish regularity).
    xcore : ndarray
        Unbiased autocorrelation of each channel (squared units of x; channels x (2*samples - 1), lags
        -(samples - 1) to samples - 1).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    L1, L2 = x.shape
    norm = np.concatenate([np.arange(1, L2 + 1), np.arange(L2 - 1, 0, -1)])
    ind = np.zeros(L1)
    xcore = np.zeros((L1, 2 * L2 - 1))
    for i in range(L1):
        # Unbiased autocorrelation: each lag divided by its number of overlapping samples
        xcore[i] = np.correlate(x[i], x[i], mode="full") / norm
        px = np.ravel(peak_det_local_search(xcore[i], f0 / fs, 1)[0])  # positive peaks
        # Peaks over the central lags (about -L2/2 to L2/2), where enough samples overlap for a
        # reliable estimate
        ix = np.flatnonzero(px[int(mround(L2 / 2)) - 1:int(mround(3 * L2 / 2))])
        # Irregularity of the peak spacing (s): near zero for a periodic interference; the
        # sample standard deviation, 0 for one spacing and NaN for none, as MATLAB's std
        d = np.diff(ix)
        ind[i] = (np.std(d, ddof=1) if len(d) > 1 else 0.0 if len(d) == 1 else np.nan) / fs
    return ind, xcore
