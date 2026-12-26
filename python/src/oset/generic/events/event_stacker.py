"""
event_stacker - Synchronous event stacking from a signal and event indexes.

Revision History:
    2020: First release (MATLAB EventStacker)
    2023: Debugged and renamed from the deprecated EventStacker; asymmetric mode added
    2026: Python port (0-based event indexes)
    2026: An event whose window lies outside the signal gives a zero row and num_non_zeros 0 (it
        raised an error)
    2026 (v5.1.0): Help: the example is self-contained (it defines its synthetic signal, sampling
        frequency and peak indexes, and imports what it calls) and runs as a doctest.

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np


def event_stacker(signal, event_indexes, event_bounds, method=None):
    """Stack the samples around each event as the rows of a matrix.

    Cuts a fixed-length window of the signal around each event (R-peak, stimulus time)
    and stacks the windows as the rows of a matrix, aligned on the event sample. The
    stacked matrix is the usual input of ensemble methods: averaging
    (``robust_weighted_average``), beat-to-beat variability and signal quality indexes,
    template subtraction (``event_canceller``) and per-event SNR (``event_snr``).

    With a scalar width the window is symmetric (half the width on either side of the
    event); with ``[left_wing_len, right_wing_len]`` it is asymmetric, which suits
    waveforms that extend further on one side of the fiducial point (for the ECG, the
    T-wave after the R-peak). The parts of a window that fall outside the signal (events
    near the record ends) are left at zero, and ``num_non_zeros`` gives the number of
    signal samples actually stacked for each event.

    Parameters
    ----------
    signal : array_like
        Input signal, vector (1-D, or 2-D with one row or one column). Any amplitude unit.
    event_indexes : array_like of int
        Event sample indexes (0-based, within 0..len(signal)-1).
    event_bounds : int or array_like of 2 ints
        Window around each event, in samples: a scalar is the event width (odd); an even
        width is increased by one (with a warning), giving (event_bounds - 1)/2 samples
        on either side of the event. A two-element ``[left_wing_len, right_wing_len]``
        gives the number of samples before and after the event (asymmetric events); the
        width is then left_wing_len + right_wing_len + 1.
    method : str, optional
        Stacking method; only 'unnormalized' (default) is available.

    Returns
    -------
    stacked_events : ndarray
        N x W matrix, N = len(event_indexes) and W the window width; row k holds the
        window of event k, with the event at column (W - 1)/2 (scalar mode) or
        left_wing_len (asymmetric mode), 0-based, and zeros where the window exceeds the
        signal. Units of signal.
    num_non_zeros : ndarray
        Number of signal samples stacked for each event (length N; W except for the
        events near the signal ends); W - num_non_zeros is the number of zero-padded
        samples.

    Examples
    --------
    Beats from 250 ms before to 450 ms after each R-peak (a synthetic record of 10 s at 250 Hz with twelve unit pulses as beats):

    >>> import numpy as np
    >>> fs = 250.0  # Hz
    >>> t = np.arange(2500) / fs  # 10 s
    >>> r_peaks = np.arange(100, 2500, 200)  # one beat every 0.8 s (0-based samples)
    >>> ecg = 0.01 * np.sin(2 * np.pi * 7.3 * t)  # a synthetic record (arbitrary units)
    >>> ecg[r_peaks] += 1.0
    >>> from oset.generic.events import event_stacker
    >>> beats, _ = event_stacker(ecg, r_peaks, np.round(np.array([0.25, 0.45]) * fs))
    >>> beats.shape
    (12, 175)
    """
    signal = np.asarray(signal, dtype=float)
    if signal.ndim > 2 or (signal.ndim == 2 and min(signal.shape) != 1):
        raise ValueError("First input should be a vector")
    signal = signal.ravel()
    method = method or "unnormalized"
    if method != "unnormalized":
        raise ValueError("Undefined method")
    ev = np.asarray(event_indexes, dtype=int).ravel()
    n = len(signal)
    nz = np.zeros(len(ev))
    # Left and right wing lengths of the window: equal halves of an odd width, or given
    bounds = np.asarray(event_bounds).ravel()
    if bounds.size == 1:
        width = int(bounds[0])
        if width % 2 == 0:
            width += 1
            warnings.warn("event_bounds must be odd valued (in scalar mode); automatically "
                          "modified to the closest greater odd value.", stacklevel=2)
        left0 = right0 = width // 2
    elif bounds.size == 2:
        left0, right0 = int(bounds[0]), int(bounds[1])
    else:
        raise ValueError("event_bounds can be either a scalar or a two-element vector")
    # Copy each window into its row, aligned on the event column (left0); the window and
    # the row are cropped by the same number of samples at the signal ends (zero padding)
    stacked = np.zeros((len(ev), left0 + right0 + 1))
    for m, k in enumerate(ev):
        start, stop = max(k - left0, 0), min(k + right0, n - 1)
        if stop >= start:  # a window outside the signal leaves a zero row
            stacked[m, left0 - (k - start):left0 + (stop - k) + 1] = signal[start:stop + 1]
        nz[m] = max(stop - start + 1, 0)
    return stacked, nz
