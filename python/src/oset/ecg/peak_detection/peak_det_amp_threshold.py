"""
peak_det_amp_threshold - R-peak detection by sliding-window extremum search and
amplitude thresholding.

Revision History:
    2006: First release
    2020: Used logical indexing for speed improvement
    2023: Renamed from deprecated version PeakDetection6 and combined with PeakDetection20
    2026: Python version rewritten from the MATLAB code (0-based indexes).
    2026 (v5.1.0): A record without candidate peak (e.g. all zeros) returns no peak, as in MATLAB
        (level 'MAX' raised an error, 'MEDIAN' and 'MEAN' gave a warning). The half window of
        peak_det_simple is floor(0.5/ff) also when ff = 1/w (see peak_det_simple).

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.peak_detection.peak_det_simple import peak_det_simple


def peak_det_amp_threshold(x, ff, th, flag=None, level=None):
    """R-peak detection by sliding-window extremum search and amplitude thresholding.

    Two-step detector. Candidate peaks are first found with
    :func:`peak_det_simple`: every sample that is the extremum of ``x`` within
    a window of about one expected beat period (half window
    ``floor(0.5/ff)`` samples) is a candidate. Candidates whose absolute
    amplitude is below ``th`` times a reference amplitude are then rejected
    as T-waves, P-waves or noise. The reference is the maximum, median or
    mean of the absolute candidate amplitudes (``level``). The median and mean
    references are less sensitive than the maximum to a single large
    artifact.

    Parameters
    ----------
    x : array_like
        ECG signal, 1-D (any orientation) of length N, baseline wander removed (any
        amplitude unit: the thresholds are relative).
    ff : float
        Approximate heart rate normalized by the sampling frequency, i.e.
        ``HR/fs`` with HR in Hz (beats per sample, e.g. ``1.2/1000``).
    th : float
        Rejection threshold, a fraction of the reference amplitude (unitless, e.g. 0.3);
        candidates with ``abs(x) < th * reference`` are removed.
    flag : int, optional
        1 to detect positive peaks, 0 for negative peaks. Default (None):
        positive if ``abs(max(x)) > abs(min(x))``, negative otherwise.
    level : {'MAX', 'MEDIAN', 'MEAN'}, optional
        Reference amplitude of the absolute candidate peaks. Default ``'MAX'``.

    Returns
    -------
    peaks : ndarray
        Binary impulse train of the detected R-peaks, length N.
    peak_indexes : ndarray of int
        0-based sample indexes of the detected R-peaks.

    Notes
    -----
    Two peaks closer than ``floor(0.5/ff)`` samples cannot both be detected,
    so beats faster than about twice the expected rate are missed; for beat
    periods much longer than ``1/ff``, secondary extrema between beats may
    become candidates, which the amplitude threshold is meant to reject.
    Remove the baseline wander before detection; the amplitude test assumes
    a zero baseline.

    Examples
    --------
    R-peaks of a baseline-corrected ECG sampled at 1 kHz, heart rate ~1.2 Hz;
    peaks below 30% of the median R amplitude are rejected:

    >>> peaks, idx = peak_det_amp_threshold(ecg, 1.2 / 1000, 0.3, None, "MEDIAN")  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()

    # Default values of the optional arguments
    if flag is None:
        flag = int(abs(np.max(x)) > abs(np.min(x)))
    if level is None or len(level) == 0:
        level = "MAX"

    # Candidate peaks: extrema of x over windows of about one beat period
    omit_close_peaks = False
    peaks, _ = peak_det_simple(x, ff, flag, omit_close_peaks)

    # Reject candidates below th times the reference absolute amplitude
    I = np.flatnonzero(peaks)
    if level not in ("MAX", "MEDIAN", "MEAN"):
        raise ValueError("Unknown level detection method")
    if I.size == 0:  # no candidate (e.g. an all-zero record): no peak, as in MATLAB
        return peaks, I
    if level == "MAX":
        mx = np.max(np.abs(x[I]))
        J = np.abs(x[I]) < th * mx
    elif level == "MEDIAN":
        med = np.median(np.abs(x[I]))
        J = np.abs(x[I]) < th * med
    elif level == "MEAN":
        mn = np.mean(np.abs(x[I]))
        J = np.abs(x[I]) < th * mn
    else:
        raise ValueError("Unknown level detection method")

    peaks[I[J]] = 0
    peak_indexes = np.flatnonzero(peaks)
    return peaks, peak_indexes
