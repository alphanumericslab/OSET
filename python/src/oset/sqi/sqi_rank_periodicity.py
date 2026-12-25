"""
sqi_rank_periodicity - Channel ranking by periodicity: the periodic component analysis (PiCA)
measure.

The periodicity measure of periodic component analysis (Sameni et al. 2008) on a single
channel: the correlation of the signal with itself one beat later, at the same cardiac phase,
normalized by its power. A channel whose beats repeat closely (a clean ECG or fetal ECG
component) scores near 1; noise scores near 0. Channels are ranked by decreasing index, e.g.
to select the fetal components of a source separation of abdominal recordings. A channel
with a NaN index (e.g. an all-zero channel, 0/0) is ranked last.

Revision History:
    2020: First release
    2026: Renamed from SQI6; Python implementation (0-based channel numbers)
    2026: Channels with a NaN index (e.g. an all-zero channel, 0/0) are ranked last (MATLAB sort
        'descend' ranked them first)

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

References:
    R. Sameni, C. Jutten, M. B. Shamsollahi, Multichannel electrocardiogram decomposition
    using periodic component analysis, IEEE Transactions on Biomedical Engineering
    2008;55(8):1935-1940, doi:10.1109/TBME.2008.919714.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.phase.synchronous_phase_samples import synchronous_phase_samples


def sqi_rank_periodicity(x, peaks):
    """Rank channels by decreasing mean(x(T0) x(T1)) / mean(x^2).

    (T0, T1) are the sample pairs of equal cardiac phase of consecutive beats
    (synchronous_phase_samples, from the R-peaks of the channel). The samples before the first
    R-peak have no previous beat and are paired with the samples one mean RR interval later.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples), in any amplitude unit (the index is a
        dimensionless ratio).
    peaks : list of array_like
        R-peak impulse train of each channel (one per channel, samples long; ones at the R-peaks,
        zeros elsewhere).

    Returns
    -------
    values : ndarray
        Index values of the channels (dimensionless), sorted (best first; NaN last).
    ranking : ndarray of int
        0-based channel numbers in the same order.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    ind = np.zeros(x.shape[0])
    for ch, xc in enumerate(x):
        # Mean RR interval (samples) and the sample pairs of equal phase in consecutive beats
        pk = np.ravel(peaks[ch])
        T = np.mean(np.diff(np.flatnonzero(pk)))
        T0, T1 = synchronous_phase_samples(pk)
        # The samples before the first pair have no previous beat: pair them with the samples one
        # mean RR interval later
        before = np.arange(T0[0])
        T0 = np.concatenate([before, T0]).astype(int)
        T1 = np.concatenate([before + int(mround(T)), T1]).astype(int)
        # One-beat-lag correlation normalized by the power (near 1 for repeating beats)
        ind[ch] = np.mean(xc[T0] * xc[T1]) / np.mean(xc ** 2)
    # Decreasing index, ties in channel order; a NaN index (e.g. of a dead channel) is ranked last
    ranking = np.argsort(-ind, kind="stable")
    return ind[ranking], ranking
