"""
peak_det_matched_filter_segment - Matched-filter R-peak detection with a
template cut from the signal, and RR-interval outlier correction.

Revision History:
    2018: First release
    2026: Renamed from MFPeakDetector; Python port (0-based indexes).
        PP_diff_wlen is limited to the number of RR intervals (trimmed_filter
        raised an error otherwise); the delay of the causal envelope smoothing
        is compensated, as in peak_det_matched_filter_pwr_env (the peaks were
        about wlen/2 samples late).
    2026 (v5.1.0): With fewer than two detected peaks the RR outputs are empty (it raised
        "Window length must be greater than 0.").

Authors:
    Reza Sameni, 2018-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.generic.filters.trimmed_filter import trimmed_filter


def peak_det_matched_filter_segment(x, template_start, template_stop, type, wlen, PP_diff_wlen, PP_diff_th,
                                    average_peak_det_rate, fs, plotflag=0):
    """Matched-filter R-peak detection with a template cut from the signal, and RR-interval outlier correction.

    A segment of the signal itself, ``x[template_start : template_stop + 1]``,
    typically one clean beat or QRS complex chosen by the user, serves as the
    template: the time-reversed segment is the impulse response of a matched
    filter, normalized by its mean power, which emphasizes the beats that
    resemble the chosen one. The power of the output is smoothed by a moving
    average of ``wlen`` samples and its square root forms an envelope with one
    bump per beat. Both causal filters are delay-compensated (the outputs are
    advanced by ``round(L/2) - 1`` samples, L the filter length, and
    zero-padded at the end). The R-peaks are the local maxima of the envelope
    found by ``peak_det_local_search`` with the expected rate
    ``average_peak_det_rate``. Finally, the RR intervals are smoothed by a
    sliding ``trimmed_filter`` over ``PP_diff_wlen`` beats, and every RR
    interval that deviates from its smoothed value by more than ``PP_diff_th``
    samples is replaced by the smoothed value (outliers due to missed or extra
    beats). ``peak_det_matched_filter_pwr_env`` is the version with a given
    template.

    Parameters
    ----------
    x : array_like
        ECG signal, vector of length N (any amplitude unit).
    template_start, template_stop : int
        First and last samples (0-based, inclusive) of the template segment.
    type : str
        Smoothing mode of the RR intervals, a ``trimmed_filter`` mode ('mean'
        moving average, 'median' moving median, ...).
    wlen : int
        Moving-average window of the matched filter output power, in samples
        (e.g. about the QRS width).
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
    plotflag : int, optional
        1 plots the signal, the matched filter output and its envelope.
        Default 0.

    Returns
    -------
    rr_corrected : ndarray
        RR intervals in samples, with the outliers replaced by their smoothed
        values (length K-1; empty when fewer than two peaks are detected).
    rr_intervals : ndarray
        Raw RR intervals of the detected peaks, in samples (length K-1; empty when fewer than
        two peaks are detected).
    peak_indexes : ndarray of int
        Sample indexes (0-based) of the K detected peaks.

    Notes
    -----
    - For an odd ``wlen`` the compensated envelope is the centered moving
      average; for an even ``wlen`` a half-sample delay remains.
    - The last samples of the outputs are zeros (delay compensation), so a
      beat at the very end of the record may be missed.

    Examples
    --------
    Template: the beat between samples 1200 and 1299 of an ECG at 500 Hz:

    >>> rr, rr_raw, idx = peak_det_matched_filter_segment(
    ...     ecg, 1200, 1299, "median", 25, 5, 50, 1.2, 500.0)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()
    start, stop = int(np.ravel(template_start)[0]), int(np.ravel(template_stop)[0])
    # Matched filter: the time-reversed template segment, normalized by its power
    template = x[start:stop + 1][::-1]
    out = lfilter(template, np.mean(template ** 2), x)
    lag = int(mround(len(template) / 2))  # delay compensation: advance by round(L/2) - 1 samples
    out = np.concatenate([out[lag - 1:], np.zeros(lag - 1)])
    # Power envelope: causal moving average of the squared output, square root
    smoothed = np.sqrt(lfilter(np.ones(wlen), wlen, out ** 2))
    # The causal moving average delays the envelope by (wlen - 1)/2 samples;
    # compensated as the matched filter delay
    lag2 = int(mround(wlen / 2))
    smoothed = np.concatenate([smoothed[lag2 - 1:], np.zeros(lag2 - 1)])
    # R-peaks: local maxima of the envelope over about one expected beat period
    _, peak_indexes = peak_det_local_search(smoothed, average_peak_det_rate / fs, 1)
    # RR-interval correction: intervals far from their trimmed-filter smoothed value
    # (missed or extra beats) are replaced by it
    rr = np.diff(peak_indexes).astype(float)
    rr_corrected = rr.copy()
    if len(rr) > 0:  # with fewer than two peaks there is no RR interval
        PP_diff_wlen = min(int(PP_diff_wlen), len(rr))
        rr_smoothed = np.ravel(trimmed_filter(rr, type, PP_diff_wlen))
        bad = np.abs(rr - rr_smoothed) > PP_diff_th
        rr_corrected[bad] = rr_smoothed[bad]
    if plotflag == 1:
        t = np.arange(len(x)) / fs
        plt.figure()
        plt.plot(t, x, label="Input signal")
        plt.plot(t, out, "r", label="Matched filter output")
        plt.plot(t, smoothed, "k", label="Smoothed matched filter output")
        plt.grid(True)
        plt.legend()
        plt.xlabel("time(s)")
        plt.ylabel("Amplitude")
    return rr_corrected, rr, peak_indexes
