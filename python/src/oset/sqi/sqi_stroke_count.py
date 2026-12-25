"""
sqi_stroke_count - Signal quality index: number of up and down strokes larger than a
given amplitude in consecutive windows of each channel (muscle artifact).

A stroke is a monotone excursion of the signal between two turning points whose
height exceeds `min_stroke` (a turning point is accepted only once the signal has
moved back from it by more than `min_stroke`: a hysteresis zig-zag, so that small
ripples do not split a stroke). Strokes are counted in consecutive windows of
`window_s`; a stroke belongs to the window in which it ends. The last stroke of the
record, whose end is not confirmed by a reversal before the record ends, is not
counted. Muscle tremor gives many
fast strokes; the waves of a beat give a few. The Philips DXL algorithm calls
artifact present 'when more than 16 up-and-down strokes exceeding 1mm in amplitude
are detected within 1 second' (1 mm = 100 µV at standard gain).

    counts, starts = sqi_stroke_count(x, fs)

Revision History:
    2026: First release (ecg-diagnosis project); help text and comments shared with the
        MATLAB port.
    2026: A column vector (samples x 1) is one channel, as in MATLAB (it was samples channels).

Authors:
    Reza Sameni, 2026

References:
    Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J (PH110C), 12/2025,
    Table 6-11 (Morphology Lead Measurements), parameter AFACT, p. 104 of the PDF.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _strokes_end(v, h):
    """0-based samples of the turning points that end a stroke of height > h (hysteresis zig-zag).

    The signal is followed in its current direction, keeping the running extreme; a turning
    point is confirmed (and ends a stroke) once the signal has moved back from that extreme
    by more than h, and the search then continues in the opposite direction from the current
    sample. Before the first stroke the direction is unknown, so the running maximum and
    minimum are both tracked until they differ by more than h.
    """
    ends = []
    if v.size < 2:
        return ends
    # Until the first stroke is found the direction is unknown: track the running maximum and minimum.
    lo_i = hi_i = 0
    direction = 0                      # +1 rising, -1 falling, 0 not yet known
    ext_i = 0
    for i in range(1, v.size):
        s = v[i]
        if direction == 0:
            if s > v[hi_i]:
                hi_i = i
            if s < v[lo_i]:
                lo_i = i
            if v[hi_i] - v[lo_i] > h:   # the first stroke: from the earlier extreme to the later one
                direction = 1 if hi_i > lo_i else -1
                ext_i = hi_i if direction == 1 else lo_i
        elif direction == 1:
            # Rising: follow the maximum; a fall of more than h below it ends the stroke at the maximum.
            if s > v[ext_i]:
                ext_i = i
            elif v[ext_i] - s > h:
                ends.append(ext_i)
                direction, ext_i = -1, i
        else:
            # Falling: follow the minimum; a rise of more than h above it ends the stroke at the minimum.
            if s < v[ext_i]:
                ext_i = i
            elif s - v[ext_i] > h:
                ends.append(ext_i)
                direction, ext_i = 1, i
    return ends


def sqi_stroke_count(x, fs, min_stroke=100.0, window_s=1.0):
    """Strokes per window and channel.

    Hysteresis zig-zag strokes of more than `min_stroke`, counted in consecutive windows by
    the window of their end sample (see the module docstring).

    Parameters
    ----------
    x : array_like
        Channels x samples (same unit as `min_stroke`, e.g. µV); a vector (1-D, row or column) is one
        channel.
    fs : float
        Sampling frequency (Hz).
    min_stroke : float, optional
        Smallest stroke height. Default 100 (µV: 1 mm at 10 mm/mV).
    window_s : float, optional
        Window length (s), at least one sample; consecutive, not overlapping. A last window
        shorter than half a window is not a window of its own: its samples join the
        previous window. Default 1 s.

    Returns
    -------
    counts : ndarray of int
        Channels x windows: the number of strokes ending in each window.
    starts : ndarray of int
        0-based first sample of each window.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if 1 in x.shape:                      # a vector, any orientation, is one channel
        x = x.reshape(1, -1)
    n_ch, n = x.shape
    # Consecutive windows of window_s. A short tail of less than half a window is not a window of its own: it joins
    # the last window.
    w = max(1, int(np.round(window_s * fs)))  # at least one sample: arange needs a nonzero step
    starts = np.arange(0, n, w)
    if starts.size > 1 and n - starts[-1] < w / 2:
        starts = starts[:-1]
    counts = np.zeros((n_ch, starts.size), dtype=int)
    for c in range(n_ch):
        ends = np.asarray(_strokes_end(x[c], min_stroke), dtype=int)
        # A stroke counts in the window holding its end sample; ends in a merged tail go to the last window.
        if ends.size:
            k = np.minimum(ends // w, starts.size - 1)
            np.add.at(counts[c], k, 1)
    return counts, starts
