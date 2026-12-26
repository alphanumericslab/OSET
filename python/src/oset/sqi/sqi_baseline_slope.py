"""
sqi_baseline_slope - Signal quality index: slope of the baseline wander in consecutive
windows of each channel.

The baseline of each channel is estimated by two cascaded sliding medians (de Chazal et
al. 2004): a 200 ms median removes the P waves and the QRS complexes, and a 600 ms median
of its output removes the T waves, leaving the slow wander of the isoelectric level. The
record is then cut into consecutive windows of `window_s`, and in each window the slope
of the baseline is the least-squares straight-line slope against time (unit per second,
signed). A large slope flags respiration or electrode-motion wander. The Philips DXL
algorithm calls baseline wander present when 'a steady baseline wander exceeding
10mm/sec is present', i.e. 1 mV/s at the standard gain of 10 mm/mV (1000 uV/s for a
signal in uV).

The input must not be high-pass filtered: a high-pass filter removes the wander that the
index measures.

    slope, starts, baseline = sqi_baseline_slope(x, fs)

Revision History:
    2026: First release (ecg-diagnosis project); help text and comments shared with the
        MATLAB port.
    2026 (v5.1.0): A column vector (samples x 1) is one channel, as in MATLAB (it was taken as
        one-sample channels, giving an all-zero slope of the wrong shape).

Authors:
    Reza Sameni, 2026

References:
    P. de Chazal, M. O'Dwyer, R. B. Reilly, Automatic classification of heartbeats using
    ECG morphology and heartbeat interval features, IEEE Transactions on Biomedical
    Engineering 2004;51(7):1196-1206, doi:10.1109/TBME.2004.827359 (the 200 ms and
    600 ms median filters).
    Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J (PH110C), 12/2025,
    Table 6-11 (Morphology Lead Measurements), parameter WANDER, p. 105 of the PDF.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.ndimage import median_filter


def sqi_baseline_slope(x, fs, window_s=1.0, median_ms=(200.0, 600.0)):
    """Baseline slope per window and channel.

    Two cascaded sliding medians estimate the baseline; its least-squares slope against
    time is computed in consecutive windows (see the module docstring).

    Parameters
    ----------
    x : array_like
        Channels x samples (unit u, e.g. µV), as recorded, not high-pass filtered; a vector
        of either orientation (1-D, 1 x samples or samples x 1) is one channel.
    fs : float
        Sampling frequency (Hz).
    window_s : float, optional
        Window length (s), at least 2 samples; consecutive, not overlapping. A last window
        shorter than half a window is not a window of its own: its samples join the
        previous window. Default 1 s.
    median_ms : tuple of float, optional
        Lengths of the cascaded sliding medians (ms), applied in order; each is rounded
        (half to even) to samples and made odd, and the record ends are padded with the
        edge value. Default (200, 600).

    Returns
    -------
    slope : ndarray
        Channels x windows: the baseline slope (u per second; signed). A one-sample
        record has slope 0.
    starts : ndarray of int
        0-based first sample of each window.
    baseline : ndarray
        Channels x samples: the estimated baseline (unit u).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if 1 in x.shape:
        x = x.reshape(1, -1)  # a vector of either orientation is one channel
    n_ch, n = x.shape
    # Baseline: cascaded sliding medians along time, each channel on its own. The first (200 ms) removes the P waves
    # and the QRS complexes, the second (600 ms) the T waves. Each length is rounded to an odd number of samples so
    # that the median is centered on its sample; the ends are padded with the edge value.
    b = x
    for m in median_ms:
        w = max(1, int(np.round(m * fs / 1000.0)))
        w += 1 - w % 2
        b = median_filter(b, size=(1, w), mode="nearest")
    # Consecutive windows of window_s (at least 2 samples, the fewest a slope needs). A short tail of less than half
    # a window is not a window of its own: it joins the last window, which then runs to the end of the signal.
    w = max(2, int(np.round(window_s * fs)))
    starts = np.arange(0, n, w)
    if starts.size > 1 and n - starts[-1] < w / 2:
        starts = starts[:-1]
    slope = np.zeros((n_ch, starts.size))
    for k, s0 in enumerate(starts):
        e = n if k == starts.size - 1 else s0 + w
        # Time in seconds, so that the slope is in u per second.
        t = np.arange(s0, e) / fs
        # A one-sample window (a one-sample signal) has no slope; it keeps 0.
        if t.size < 2:
            continue
        # Least-squares slope of the baseline on time: sum((b - mean b) (t - mean t)) / sum((t - mean t)^2).
        tc = t - t.mean()
        slope[:, k] = (b[:, s0:e] - b[:, s0:e].mean(axis=1, keepdims=True)) @ tc / np.sum(tc ** 2)
    return slope, starts, b
