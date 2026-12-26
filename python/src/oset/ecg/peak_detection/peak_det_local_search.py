"""
peak_det_local_search - R-peak detection by a local extremum search, with
optional heart-rate refinement rounds.

Revision History:
    2006: First release
    2022: Added multi-iteration feature (remains backward compatible)
    2023: Renamed from deprecated version PeakDetection()
    2026: Help expanded
    2026: Python version rewritten from the MATLAB code (0-based indexes).
    2026-12-24: The refinement rounds stop when fewer than two peaks remain
        or the refined rate is non-finite or non-positive; the last valid
        detection is returned (a single impulse or an all-zero input raised
        an error with num_rounds > 1).
    2026 (v5.1.0): The half window of peak_det_simple is floor(0.5/ff) also when ff = 1/w (it
        could be one sample short; see peak_det_simple).

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.peak_detection.peak_det_simple import peak_det_simple


def peak_det_local_search(x, ff, flag=None, num_rounds=None, hr_update_fraction=None,
                          omit_close_peaks=None):
    """R-peak detection by a local extremum search, with optional heart-rate refinement rounds.

    Detects R-peaks with ``peak_det_simple``: every sample that is the maximum
    (or minimum) of ``x`` within a window of about one expected beat period,
    centered on it, is an R-peak. With ``num_rounds > 1``, the expected rate is
    then re-estimated from the detected peaks as ``hr_update_fraction``
    divided by the median RR interval, and the detection is repeated with it.
    The fraction (default 1.05) makes the window slightly shorter than the
    median beat period, so that beats a little faster than the median are not
    missed. This adapts a rough initial rate ``ff`` to the actual heart rate
    of the record.

    Parameters
    ----------
    x : array_like
        ECG signal, vector of length N (any orientation), baseline wander
        removed (any amplitude unit: the thresholds are relative).
    ff : float
        Approximate heart rate normalized by the sampling frequency, i.e.
        ``ff = HR/fs`` with HR in Hz (beats per sample, e.g. 1.2/1000).
    flag : int, optional
        1 to detect positive peaks, 0 for negative peaks, 2 to select the
        polarity automatically in ``peak_det_simple``. Default (None):
        positive if ``abs(max(x)) > abs(min(x))``, negative otherwise.
    num_rounds : int, optional
        Number of detection rounds, 1 to 3 (default 1: a single detection
        with ``ff``).
    hr_update_fraction : float, optional
        The rate of the next round is this fraction divided by the median RR
        interval (default 1.05).
    omit_close_peaks : bool, optional
        True to remove, from each pair of successive peaks closer than half
        the expected beat period, the earlier one (see ``peak_det_simple``);
        False (default) keeps all peaks.

    Returns
    -------
    peaks : ndarray, shape (N,)
        Binary impulse train of the detected R-peaks.
    peak_indexes : ndarray of int
        Sample indexes (0-based) of the detected R-peaks.

    Notes
    -----
    - The search window spans about one beat period ``1/ff``, so beats faster
      than about twice the expected rate are missed, and for beat periods
      much longer than ``1/ff`` secondary extrema (e.g. large T waves) can be
      detected; the refinement rounds reduce this sensitivity to ``ff``.
    - Remove the baseline wander before detection.
    - The refinement rounds stop early when the previous detection has fewer
      than two peaks (no RR interval) or the refined rate is not finite and
      positive; the last valid detection is then returned.

    Examples
    --------
    R-peaks of an ECG sampled at 1 kHz, initial rate 1.2 Hz, two rounds:

    >>> peaks, idx = peak_det_local_search(ecg, 1.2 / 1000, None, 2)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()

    # Optional inputs; the default polarity follows the dominant extremum of x
    if flag is None:
        flag = int(abs(np.max(x)) > abs(np.min(x)))

    if num_rounds is None:
        num_rounds = 1
    elif num_rounds > 3:
        raise ValueError("Number of R-peak detections not supported")

    if hr_update_fraction is None:
        hr_update_fraction = 1.05

    if omit_close_peaks is None:
        omit_close_peaks = False

    # First detection with the given rate
    peaks, peak_indexes = peak_det_simple(x, ff, flag, omit_close_peaks)

    # Refinement rounds: the rate is re-estimated from the median RR interval of the previous
    # detection
    if num_rounds > 1:
        for _ in range(num_rounds - 1):
            if len(peak_indexes) < 2:
                break  # no RR interval: keep the last valid detection
            rr_intervals = np.diff(peak_indexes)
            ff_new = hr_update_fraction / np.median(rr_intervals)  # beats per sample
            if not (np.isfinite(ff_new) and ff_new > 0):
                break  # invalid refined rate: keep the last valid detection
            ff = ff_new
            peaks, peak_indexes = peak_det_simple(x, ff, flag, omit_close_peaks)

    return peaks, peak_indexes
