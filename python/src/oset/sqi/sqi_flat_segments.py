"""
sqi_flat_segments - Signal quality index: the windows of each channel in which the
signal is flat (lead off, disconnected electrode, missing channel) or clipped at a
constant value.

A window of `window_ms` is flat when the peak-to-peak range of the signal in it is at
most `flat_range`. A lead with an electrode attached carries the ECG, noise and
baseline drift, so it is never flat over a few hundred milliseconds of the beat cycle;
a lead whose electrode is off reads a constant (or, on saturation, the rail value) on
most machines. The window must be long enough to span the isoelectric segments of a
beat (e.g. 300 ms; the TP segment of a slow rhythm can be flat on its own at the
resolution of the recorder).

    flat, starts = sqi_flat_segments(x, fs)

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A column vector (samples x 1) is one channel, as in MATLAB (it was samples channels).

Authors:
    Reza Sameni, 2026

References:
    G. D. Clifford, J. Behar, Q. Li, I. Rezek, Signal quality indices and data fusion
    for determining clinical acceptability of electrocardiograms, Physiological
    Measurement 2012;33(9):1419-1433, doi:10.1088/0967-3334/33/9/1419 (flat-line
    and saturation checks of the 12-lead ECG).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def sqi_flat_segments(x, fs, window_ms=300.0, flat_range=10.0):
    """Flat windows of each channel (lead off, disconnected electrode, clipping).

    A window is flat when the peak-to-peak range of the signal in it is at most ``flat_range``;
    see the module docstring for the choice of the window. A window containing NaN is not flat.

    Parameters
    ----------
    x : array_like
        Channels x samples (unit u, e.g. µV), as recorded; a vector (1-D, row or column) is one
        channel.
    fs : float
        Sampling frequency (Hz).
    window_ms : float, optional
        Window length (ms; at least 2 samples); consecutive, not overlapping; a last window
        shorter than half a window is dropped (its samples join the previous window).
        Default 300 ms.
    flat_range : float, optional
        Largest peak-to-peak range (u) of a flat window. Default 10 (µV).

    Returns
    -------
    flat : ndarray of bool
        Channels x windows: True where the window is flat.
    starts : ndarray of int
        0-based first sample of each window.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if 1 in x.shape:                      # a vector, any orientation, is one channel
        x = x.reshape(1, -1)
    n_ch, n = x.shape
    # Consecutive windows of window_ms (at least 2 samples). A short tail of less than half a window is not a window
    # of its own: it joins the last window, which then runs to the end of the signal.
    w = max(2, int(np.round(window_ms * fs / 1000.0)))
    starts = np.arange(0, n, w)
    if starts.size > 1 and n - starts[-1] < w / 2:
        starts = starts[:-1]
    flat = np.zeros((n_ch, starts.size), dtype=bool)
    for k, s0 in enumerate(starts):
        e = n if k == starts.size - 1 else s0 + w
        seg = x[:, s0:e]
        # Flat: the peak-to-peak range in the window does not exceed flat_range (a constant or a clipped signal).
        flat[:, k] = (seg.max(axis=1) - seg.min(axis=1)) <= flat_range
    return flat, starts
