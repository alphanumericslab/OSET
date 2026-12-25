"""
avg_beat_calculator - Mean and standard deviation of ECG beats around R-peaks.

Revision History:
    2010: First release
    2023: Renamed from deprecated version ECGBeatVariance and integrated with the
          offset feature of the deprecated ECGBeatVariance2
    2026: Python port

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def avg_beat_calculator(x, peaks, wlen, offset_method=None):
    """Mean and standard deviation of the ECG beats around R-peaks.

    A window of ``2*wlen`` samples is cut around each marked R-peak, from
    ``wlen - 1`` samples before the peak to ``wlen`` samples after it (the peak
    is sample ``wlen - 1`` of the window, 0-based). An optional per-beat offset
    (the window mean or the peak amplitude) is removed from each window, and the
    windows are averaged sample by sample, giving the ensemble-average beat and
    its sample-wise standard deviation. The signal is zero-padded by ``wlen``
    samples at both ends so that beats near the record edges are kept; their
    missing samples count as zeros in the average. The beats must be roughly
    aligned on the R-peak and of similar length; for beats of varying length,
    see :func:`avg_beat_calculator_phase_domain`.

    Parameters
    ----------
    x : array_like
        Single-channel ECG signal (vector, any orientation; any amplitude unit).
    peaks : array_like
        R-peak indicator of the same length as ``x``; every nonzero sample marks
        a beat (e.g. from ``peak_det_local_search``).
    wlen : int
        Half window length in samples; each beat window has ``2*wlen`` samples.
    offset_method : {'none', 'mean', 'peak'}, optional
        Per-beat offset removed before averaging (default ``'none'``):
        ``'none'`` no offset removal; ``'mean'`` mean of the beat window (aligns
        the beats on their mean level, i.e. removes the local baseline);
        ``'peak'`` amplitude of the R-peak sample (aligns the beats on the
        R-peak amplitude).

    Returns
    -------
    ECGmean : ndarray
        Mean beat, shape ``(2*wlen,)``, in the units of ``x``.
    ECGsd : ndarray
        Sample-wise standard deviation of the beats, shape ``(2*wlen,)``, in the units of ``x``,
        normalised by the number of beats N (not N - 1).

    Examples
    --------
    Average beat and beat-to-beat variability of an ECG lead (baseline removed,
    sampled at ``fs``), with 250 ms on each side of the R-peaks:

    >>> peaks, _ = peak_det_local_search(ecg, 1.2 / fs)  # doctest: +SKIP
    >>> beat, sd = avg_beat_calculator(ecg, peaks, round(0.25 * fs), "mean")  # doctest: +SKIP
    """
    # Offset method (optional, default 'none')
    offset_method = offset_method or "none"
    if offset_method not in ("none", "mean", "peak"):
        raise ValueError("Undefined offset method. Please use 'none', 'mean', or 'peak'.")
    # Zero-pad both ends by wlen samples so that the windows of the first and last beats stay in range
    x = np.concatenate([np.zeros(wlen), np.asarray(x, dtype=float).ravel(), np.zeros(wlen)])
    peaks = np.concatenate([np.zeros(wlen), np.asarray(peaks).ravel(), np.zeros(wlen)])
    # Beat positions (in the padded signal)
    I = np.flatnonzero(peaks)
    # One beat per row: window I - wlen + 1 ... I + wlen, minus the per-beat offset
    ecg = np.zeros((len(I), 2 * wlen))
    for i, k in enumerate(I):
        seg = x[k - wlen + 1:k + wlen + 1]
        off = 0.0 if offset_method == "none" else np.mean(seg) if offset_method == "mean" else x[k]
        ecg[i] = seg - off
    # Ensemble mean and SD over the beats (SD normalised by N)
    return np.mean(ecg, axis=0), np.std(ecg, axis=0)
