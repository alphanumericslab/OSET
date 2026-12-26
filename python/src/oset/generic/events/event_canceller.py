"""
event_canceller - Synchronous event cancellation: subtracts an event template at given event indexes.

Revision History:
    2020: First release (MATLAB EventCanceller)
    2026: Renamed from EventCanceller; Python port (0-based event indexes);
        cumulative subtraction: overlapping events are both subtracted (the
        later event overwrote the earlier subtraction); results unchanged
        when the events do not overlap
    2026 (v5.1.0): Help: the example is self-contained (it defines its synthetic signal, sampling
        frequency and peak indexes, and imports what it calls) and runs as a doctest.

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np


def event_canceller(signal, event, event_indexes):
    """Subtract an event template centered on each event index.

    Removes a recurring waveform of known shape from a signal by subtracting the same
    template at every occurrence. The template (for example an average ECG beat from
    ``robust_weighted_average``, or an event-related potential) is aligned on its middle
    sample with each event index (R-peaks, stimulus times) and subtracted sample by sample::

        signal_cancelled[n] = signal[n] - sum_k event[n - event_indexes[k] + c]

    where the sum runs over the events k within half the template length of sample n, and
    c is the middle sample of the template. Typical uses are maternal ECG cancellation by
    template subtraction before fetal ECG extraction, and the removal of stimulus artifacts.

    The subtractions are cumulative (each one is applied to the running output): where two
    events overlap (indexes closer than the template length, e.g. a long beat template at
    a high heart rate), both templates are subtracted from the overlapping samples, so
    that a signal made of the template repeated at the event indexes is canceled exactly.
    Events near the signal boundaries are subtracted partially (the template is cropped to
    the signal).

    Parameters
    ----------
    signal : array_like
        Input signal, vector (1-D, or 2-D with one row or one column), in any units.
    event : array_like
        Event template in the units of signal, vector (any orientation) centered on its
        middle sample. Its length must be odd; an even-length template is appended with a
        zero (with a warning), which keeps the first sample of the second half as its center.
    event_indexes : array_like of int
        Event sample indexes (0-based, within 0..len(signal)-1; samples, not seconds).

    Returns
    -------
    signal_cancelled : ndarray
        The signal after the subtraction of the template at every event index (same shape
        and units as ``signal``).

    Examples
    --------
    Cancel the average beat at the R-peaks (a synthetic record of 10 s at 250 Hz with twelve unit pulses as beats):

    >>> import numpy as np
    >>> fs = 250.0  # Hz
    >>> t = np.arange(2500) / fs  # 10 s
    >>> r_peaks = np.arange(100, 2500, 200)  # one beat every 0.8 s (0-based samples)
    >>> ecg = 0.01 * np.sin(2 * np.pi * 7.3 * t)  # a synthetic record (arbitrary units)
    >>> ecg[r_peaks] += 1.0
    >>> from oset.generic.events import event_canceller, event_stacker, robust_weighted_average
    >>> stacked, _ = event_stacker(ecg, r_peaks, 2 * round(0.3 * fs) + 1)
    >>> template = robust_weighted_average(stacked)[0]
    >>> residual = event_canceller(ecg, template, r_peaks)
    >>> residual.shape
    (2500,)
    >>> bool(np.max(np.abs(residual)) < 0.05)  # the unit pulses are canceled
    True
    """
    signal = np.asarray(signal, dtype=float)
    if signal.ndim > 2 or (signal.ndim == 2 and min(signal.shape) != 1):
        raise ValueError("First input should be a vector")
    shape = signal.shape
    signal = signal.ravel()
    # Odd template length, so that it has a well-defined center sample
    event = np.asarray(event, dtype=float).ravel()
    if len(event) % 2 == 0:
        event = np.append(event, 0.0)
        warnings.warn("event length must be odd. Automatically appended with a 0.", stacklevel=2)
    half_len = len(event) // 2
    out = signal.copy()
    n = len(signal)
    # Subtract the template around each event from the running output (cumulative, so
    # overlapping events are all subtracted); at the signal ends the window and the
    # template are cropped by the same number of samples
    for idx in np.asarray(event_indexes, dtype=int).ravel():
        start = max(idx - half_len, 0)
        stop = min(idx + half_len, n - 1)
        out[start:stop + 1] = (out[start:stop + 1]
                               - event[half_len - (idx - start):half_len + (stop - idx) + 1])
    return out.reshape(shape)
