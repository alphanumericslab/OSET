"""
pace_spike_remove - Removal of pacemaker stimuli (pace spikes) from a multichannel ECG
before filtering and QRS detection.

The samples of each spike (from `half_width_ms` before to `half_width_ms` after the
spike sample, or its extent) are replaced in every channel by the straight line between the samples
just outside them. A spike is a broadband impulse: left in the signal, a band-pass
filter spreads it into a QRS-like transient that misleads the QRS detector and the
wave delineation. The GE 12SL program does the same: it 'remembers their height and
position and then removes them' before the QRS detector filters the data (GE 12SL
Physician's Guide, p. 22).

At the edge of the record the interpolation anchor is clipped to the first or last
sample, which is then kept as is (even when it belongs to the spike); a spike that
leaves no sample strictly between the two anchors is left unchanged.

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET, with a MATLAB port kept
        in sync.
    2026: A flat extent [first, last, ...] is reshaped to 2 x spikes as in MATLAB (it raised TypeError)

Authors:
    Reza Sameni, 2026: Python version and MATLAB port

References:
    GE Healthcare, Marquette 12SL ECG Analysis Program, Physician's Guide,
    2056246-002C (12SL v23, Rev C, 2019), p. 22 (PDF page index).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def pace_spike_remove(x, spikes, fs, half_width_ms=4.0, extent=None):
    """Signal with the pace spikes replaced by linear interpolation.

    Parameters
    ----------
    x : array_like
        Channels x samples (any unit; a 1-D array is one channel).
    spikes : array_like of int
        0-based sample indexes of the spikes (e.g. from `pace_spike_detect`). Ignored when
        `extent` is given (the extent then sets the replaced samples).
    fs : float
        Sampling frequency (Hz).
    half_width_ms : float, optional
        Samples within this distance (ms) of a spike (or of its extent) are replaced; at
        least one sample on each side. Default 4 ms.
    extent : array_like of int, optional
        2 x spikes (or the flat ``[first1, last1, first2, ...]``): first and last 0-based
        sample of each spike (`pace_spike_detect`); the replaced samples then run from
        `half_width_ms` before the first to `half_width_ms` after the last, and `spikes` is
        not used. Default (None or empty): the spike sample alone.

    Returns
    -------
    y : ndarray
        Channels x samples, a copy of `x` with the spikes removed (units of `x`; a 1-D input gives a
        1 x samples array).
    """
    y = np.atleast_2d(np.array(x, dtype=float, copy=True))
    n = y.shape[1]
    # Half width in samples, at least one.
    h = max(1, int(np.round(half_width_ms * fs / 1000.0)))
    spikes = np.asarray(spikes, dtype=int).ravel()
    # Extent as 2 x spikes, read column-wise as MATLAB reshape(extent, 2, []) (a flat [first, last, ...] works)
    if extent is None or np.size(extent) == 0:
        ext = np.vstack([spikes, spikes])
    else:
        ext = np.asarray(extent, dtype=int).reshape(2, -1, order="F")
    # Each spike: the samples from h before its first to h after its last sample are replaced by the straight line
    # between the samples just outside them (lo and hi, clipped to the record), in every channel.
    for first, last in ext.T:
        lo, hi = max(first - h - 1, 0), min(last + h + 1, n - 1)
        # No sample lies strictly between lo and hi (a spike at the record's edge): nothing to replace.
        if hi - lo < 2:
            continue
        t = (np.arange(lo, hi + 1) - lo) / (hi - lo)
        y[:, lo:hi + 1] = y[:, [lo]] + (y[:, [hi]] - y[:, [lo]]) * t
    return y
