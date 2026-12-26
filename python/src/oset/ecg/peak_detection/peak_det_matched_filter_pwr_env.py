"""
peak_det_matched_filter_pwr_env - R-peak detection on the power envelope of a
matched filter output, with RR-interval outlier correction.

Revision History:
    2006: First release
    2023: Replaced deprecated version SMFPeakDetector
    2026: Python port (0-based peak indexes). The smoothed RR series has the
        orientation of the RR intervals (the MATLAB MEX trimmed_filter returned
        a column); 'NON-CAUSAL': the smoothed power is clipped at zero before
        the square root (the envelope could be NaN).
    2026 (v5.1.0): With fewer than two detected peaks the RR outputs are empty (it raised
        "Window length must be greater than 0.").

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import filtfilt, mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.generic.filters.trimmed_filter import trimmed_filter


def peak_det_matched_filter_pwr_env(x, matched_template, type, wlen, PP_diff_wlen, PP_diff_th,
                                    average_peak_det_rate, fs, mode=None):
    """R-peak detection on the power envelope of a matched filter output, with RR-interval outlier correction.

    The ECG is passed through a matched filter whose impulse response is
    ``matched_template`` (normalized by its mean power), which emphasizes the
    beats that resemble the template. The power of the output is smoothed by a
    moving average of ``wlen`` samples and its square root forms an envelope
    with one bump per beat. The R-peaks are the local maxima of the envelope
    found by ``peak_det_local_search`` with the expected rate
    ``average_peak_det_rate``. Finally, the RR intervals between the peaks are
    smoothed by a sliding ``trimmed_filter`` ('mean', 'median', ...) over
    ``PP_diff_wlen`` beats, and every RR interval that deviates from its
    smoothed value by more than ``PP_diff_th`` samples is replaced by the
    smoothed value, which removes the RR outliers due to missed or extra beats.

    In 'CAUSAL' mode both filters are causal and their delays (half the
    template length and half the window) are compensated by shifting the
    outputs left and zero-padding the end; in 'NON-CAUSAL' mode both are
    applied forward and backward (zero phase, no delay).

    Parameters
    ----------
    x : array_like
        ECG signal, vector of length N (any amplitude unit).
    matched_template : array_like
        Impulse response of the matched filter; for a matched filter it is
        the time-reversed beat (or QRS) template (any unit, usually that of x).
    type : str
        Smoothing mode of the RR intervals, a ``trimmed_filter`` mode
        ('mean', 'median', ...).
    wlen : int
        Moving-average window of the power envelope, in samples (e.g. about
        the QRS width).
    PP_diff_wlen : int
        Smoothing window of the RR intervals, in beats (limited to the number
        of RR intervals).
    PP_diff_th : float
        Maximum deviation of an RR interval from its smoothed value, in
        samples; larger deviations are replaced.
    average_peak_det_rate : float
        Expected heart rate in Hz (beats per second).
    fs : float
        Sampling frequency in Hz.
    mode : {'CAUSAL', 'NON-CAUSAL'}, optional
        Causal (delay-compensated) or zero-phase filtering. Default 'CAUSAL';
        any other value raises ValueError.

    Returns
    -------
    rr_interval_corrected : ndarray
        RR intervals in samples, with the outliers replaced by their smoothed
        values (length K-1; empty when fewer than two peaks are detected).
    rr_interval_differences : ndarray
        Raw RR intervals in samples (differences of the peak indexes; empty when fewer than
        two peaks are detected).
    matched_peaks_indexes : ndarray of int
        Sample indexes (0-based) of the K detected peaks.
    smoothed_matched_output : ndarray, shape (N,)
        Power envelope of the matched filter output: the moving RMS of the output of the filter
        matched_template / mean(matched_template**2) applied to x, in units of x divided by units
        of matched_template (dimensionless when the template is in the units of x).

    Notes
    -----
    - In 'NON-CAUSAL' mode the smoothed power is clipped at zero before the
      square root: the border extension of filtfilt can make it slightly
      negative near the edges.
    - In 'CAUSAL' mode the last samples of the outputs are zeros (delay
      compensation), so a beat in the last half template may be missed.

    Examples
    --------
    Template: a time-reversed average QRS of 100 ms (fs = 500 Hz):

    >>> rr, rr_raw, idx, env = peak_det_matched_filter_pwr_env(
    ...     ecg, avg_qrs[::-1], "median", 25, 5, 50, 1.2, 500.0)  # doctest: +SKIP
    """
    mode = mode or "CAUSAL"
    x = np.asarray(x, dtype=float).ravel()
    h = np.asarray(matched_template, dtype=float).ravel()
    wlen = int(wlen)
    # Matched filtering normalized by the template power, then the power envelope
    # (moving average of the squared output over wlen samples, square root); in causal
    # mode each output is advanced by half its filter length to compensate the delay
    if mode == "CAUSAL":
        out = lfilter(h, [np.mean(h ** 2)], x)
        lag = int(mround(len(h) / 2))
        out = np.concatenate([out[lag - 1:], np.zeros(lag - 1)])
        env = np.sqrt(lfilter(np.ones(wlen), [wlen], out ** 2))
        lag2 = int(mround(wlen / 2))
        env = np.concatenate([env[lag2 - 1:], np.zeros(lag2 - 1)])
    elif mode == "NON-CAUSAL":
        out = filtfilt(h, [np.mean(h ** 2)], x)
        # the reflected border extension of filtfilt can make the smoothed power
        # slightly negative near the edges: clip at zero before the square root
        env = np.sqrt(np.maximum(filtfilt(np.ones(wlen), [wlen], out ** 2), 0.0))
    else:  # MATLAB leaves the outputs undefined
        raise ValueError(f"Undefined mode {mode}")
    # R-peaks: local maxima of the envelope over about one expected beat period
    peaks, _ = peak_det_local_search(env, average_peak_det_rate / fs, 1)
    idx = np.flatnonzero(peaks)
    # RR-interval correction: intervals far from their trimmed-filter smoothed value
    # (missed or extra beats) are replaced by it
    rr = np.diff(idx).astype(float)
    if len(rr) == 0:  # fewer than two peaks: no RR interval
        return rr.copy(), rr, idx, env
    PP_diff_wlen = min(int(PP_diff_wlen), len(rr))
    smoothed = trimmed_filter(rr, type, PP_diff_wlen)
    bad = np.abs(rr - smoothed) > PP_diff_th
    corrected = rr.copy()
    corrected[bad] = smoothed[bad]
    return corrected, rr, idx, env
