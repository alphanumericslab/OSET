"""
sqi_rank_pseudo_periodicity - Channel ranking by pseudo-periodicity: mean squared deviation of the
beats from their robust weighted average.

For each channel, the beats are cut around its R-peaks and averaged by robust weighted
averaging; the index is the mean squared deviation of the beats from the average beat. A
channel whose beats repeat closely has a small index, so the channels are ranked by
increasing index. The index is in the squared unit of x: channels of comparable scale (e.g.
normalized components of a source separation) should be compared. A channel whose index is
undefined (a channel without energy, i.e. all zeros, or containing a NaN sample) gets NaN and is
ranked last.

Revision History:
    2020: First release
    2026: Renamed from SQI1; Python implementation (0-based channel numbers)
    2026 (v5.1.0): A channel without energy (all zeros) or with a NaN sample gets the index NaN
        and is ranked last (an all-zero channel had the index 0 and was ranked best)

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.events.robust_weighted_average import robust_weighted_average


def sqi_rank_pseudo_periodicity(x, peaks):
    """Rank channels by the mean squared difference between their beats and the average beat.

    The beats are windows of 2*winL samples, winL = round(RR/2) for the mean RR interval, from
    winL - 1 samples before to winL samples after each R-peak (zero-padded where the window
    leaves the record). They are averaged by robust_weighted_average (each beat weighted by the
    inverse of its residual variance about the average, so that noisy beats count less), and
    the index is the mean squared difference between the beats and the average beat; the
    smallest index is the best.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit, the same for all channels),
        e.g. the independent components of an abdominal (fetal) ECG recording.
    peaks : list of array_like
        R-peak impulse train of each channel (one per channel, samples long; ones at the
        R-peaks, zeros elsewhere; at least two peaks).

    Returns
    -------
    values : ndarray
        Index values of the channels, sorted (best first; NaN last): the mean squared deviation of
        the beats from their robust average, in squared units of x. NaN for a channel without
        energy (all zeros) or with a NaN sample.
    ranking : ndarray of int
        0-based channel numbers in the same order.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    n = x.shape[1]
    ind = np.zeros(x.shape[0])
    for ch, xc in enumerate(x):
        # A dead channel (no energy) or a NaN sample: the index is undefined (not a perfect 0)
        if not np.sum(xc ** 2) > 0:
            ind[ch] = np.nan
            continue
        loc = np.flatnonzero(np.ravel(peaks[ch])) + 1  # 1-based, as the MATLAB window bounds
        # Beats of one mean RR interval: winL - 1 samples before to winL samples after each peak
        # (floor(. + 0.5): MATLAB round of a positive value)
        winL = int(np.floor(np.mean(np.diff(loc)) / 2 + 0.5))
        rows = []
        for p in loc:
            # Near the start: zero-pad on the left; near the end: zero-pad on the right
            if p < winL:
                rows.append(np.concatenate([np.zeros(winL - p), xc[:p + winL]]))
            elif p + winL <= n:
                rows.append(xc[p - winL:p + winL])
            else:
                tail = xc[p - winL:]
                rows.append(np.concatenate([tail, np.zeros(2 * winL - len(tail))]))
        beats = np.vstack(rows)
        # Robust average beat, and the mean squared deviation of the beats from it
        mk = np.ravel(robust_weighted_average(beats)[0])
        ind[ch] = np.mean((beats - mk[None, :]) ** 2)
    # Increasing index; ties keep the channel order and NaN goes last, as MATLAB sort
    ranking = np.argsort(ind, kind="stable")
    return ind[ranking], ranking
