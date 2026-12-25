"""
peak_det_modified_pan_tompkins - R-peak detection by a modified Pan-Tompkins
energy envelope with a fixed threshold.

Revision History:
    2006: First release
    2023: Added ksigma saturation, removed a bug in the baseline wander removal
          filter and renamed from deprecated version PeakDetection2
    2026: Refractory period and T-wave rejection of the original Pan-Tompkins
          detector (refractory), on by default: large T waves were detected as
          beats (LUDB lead I: false detections 168 -> 78 of 1832 beats, none
          missed). refractory=False gives the previous results
    2026: Python version rewritten from the MATLAB code (0-based indexes).

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.saturation_tanh import saturation_tanh


def peak_det_modified_pan_tompkins(data, fs, wlen=None, fp1=None, fp2=None, th=None, ksigma=None,
                                   flag=None, refractory=None):
    """R-peak detection by a modified Pan-Tompkins energy envelope with a fixed threshold.

    Follows the processing chain of Pan and Tompkins (1985), with
    moving-average filters whose lengths scale with ``fs`` and a simpler,
    non-adaptive decision stage:

    1. Baseline removal: the output of a zero-phase low-pass filter with a
       0.05 Hz cut-off is subtracted from the signal.
    2. Low-pass: two cascaded moving averages of ``L1 = round(fs/fp2)``
       samples (first spectral zero at ``fp2``), lag-compensated by
       ``L1 - 1`` samples.
    3. High-pass: the signal minus its moving average of
       ``L2 = round(fs/fp1)`` samples (the average has its first zero at
       ``fp1``), which removes the slow P and T waves and keeps the QRS band.
    4. Derivative, squaring and a moving average of ``L3 = round(fs*wlen)``
       samples (the QRS width scale) give an energy envelope, shifted by
       ``round(L3/2) - 1`` samples to compensate the group delay.
    5. The envelope is tanh-saturated at ``ksigma`` standard deviations
       (``saturation_tanh``), so that a few artefacts do not dominate its
       maximum, and thresholded at ``th`` times its maximum. Each run of
       samples above the threshold (an envelope bump) is one candidate beat;
       its R-peak is the maximum (or minimum) of the input data within the
       bump.
    6. With the refractory rules on (default), the beat-to-beat rules of the
       original detector are applied: a candidate less than ``lockout_s``
       after the last accepted beat is dropped (refractory period), and one
       less than ``t_window_s`` after it whose maximal slope (absolute
       derivative of the band-passed signal over its envelope bump) is under
       half that of the last accepted beat is taken for a T-wave and dropped.

    Unlike the original algorithm, the threshold is fixed for the whole
    record (no adaptive signal and noise levels, no search-back); see
    ``peak_det_pan_tompkins`` for the published decision rules.

    Parameters
    ----------
    data : array_like
        ECG signal, 1-D (any orientation) of length N (any amplitude unit: the thresholds are
        relative).
    fs : float
        Sampling frequency in Hz.
    wlen : float, optional
        Moving average window of the energy envelope, in seconds. Default 0.150.
    fp1 : float, optional
        High-pass corner in Hz (first zero of the subtracted moving average).
        Default 10.
    fp2 : float, optional
        Low-pass corner in Hz (first zero of the moving averages). Default 33.3.
    th : float, optional
        Detection threshold, a fraction (unitless) of the maximum of the
        saturated envelope. Default 0.2.
    ksigma : float, optional
        Envelope saturation level, in standard deviations of the envelope.
        Default 12.
    flag : int, optional
        1 to detect positive peaks, 0 for negative peaks. Default (None):
        positive if ``abs(max(data)) > abs(min(data))``, negative otherwise.
    refractory : bool or sequence of 2 floats, optional
        Beat-to-beat rules of the original Pan-Tompkins detector, on by
        default (None or True: the published values (0.200, 0.360)); a pair
        (lockout_s, t_window_s) sets them (s); False turns them off (every
        envelope bump above the threshold is a beat, the behaviour before
        2026). With the rules on, large T-waves (e.g. 200-400 ms after the
        R-peak) are not detected as beats.

    Returns
    -------
    peaks : ndarray
        Binary impulse train of the detected R-peaks, length N.
    peak_indexes : ndarray of int
        0-based sample indexes of the R-peaks.
    width : ndarray
        Rise-to-fall width of each R-peak's envelope bump, in samples.

    Notes
    -----
    A single global threshold assumes a roughly stationary QRS amplitude; on
    long records with amplitude changes, process segments separately. The
    R-peak is searched in the input data (not the filtered signal), so it is
    the sample of extreme amplitude of the ECG within each bump.

    References
    ----------
    Pan J, Tompkins WJ. A real-time QRS detection algorithm. IEEE Trans Biomed
    Eng. 1985;32(3):230-236. doi:10.1109/TBME.1985.325532

    Examples
    --------
    R-peaks of a single-lead ECG sampled at 360 Hz, default settings:

    >>> peaks, idx, _ = peak_det_modified_pan_tompkins(ecg, 360)  # doctest: +SKIP
    """
    # Default values of the optional arguments
    if wlen is None:
        wlen = 0.150  # moving average window length 150 ms
    if fp1 is None:
        fp1 = 10  # the subtracted moving average has its first zero at 10 Hz
    if fp2 is None:
        fp2 = 33.3  # first zero of the LP moving averages at 33.3 Hz
    if th is None:
        th = 0.2
    if ksigma is None:
        ksigma = 12
    data = np.asarray(data, dtype=float).ravel()
    if flag is None:
        flag = int(abs(np.max(data)) > abs(np.min(data)))
    if refractory is None:
        refractory = True  # the default: the rules of the original detector
    rules = _refractory_rules(refractory)

    N = data.size

    L1 = mround(fs / fp2)
    L2 = mround(fs / fp1)

    # Baseline removal: subtract the zero-phase 0.05 Hz low-pass component
    x0 = data - lp_filter_zero_phase(data, 0.05 / fs)

    # LP filter: two cascaded recursive moving averages of L1 samples
    b_ma1 = np.concatenate([[1.0], np.zeros(L1 - 1), [-1.0]])
    x = lfilter(b_ma1, [L1, -L1], x0)
    x = lfilter(b_ma1, [L1, -L1], x)
    x = np.concatenate([x[L1 - 1:], np.zeros(L1 - 1) + x[-1]])  # lag compensation

    # HP filter: y = x minus its moving average of L2 samples (recursive form)
    y = lfilter(np.concatenate([[L2 - 1, -L2], np.zeros(L2 - 2), [1.0]]), [L2, -L2], x)

    # Differentiation
    z = np.diff(np.concatenate([[y[0]], y]))

    # Squaring
    w = z ** 2

    # Moving average of the squared derivative: the energy envelope
    L3 = mround(fs * wlen)
    v = lfilter(np.concatenate([[1.0], np.zeros(L3 - 1), [-1.0]]), [L3, -L3], w)
    half = mround(L3 / 2)
    v = np.concatenate([v[half - 1:], np.zeros(half - 1) + v[-1]])  # group-delay lag compensation

    v_sat = saturation_tanh(v, ksigma)  # saturate peaks

    p = (v_sat > th * np.max(v_sat)).astype(int)  # potential peaks

    # Edge detection: each run of above-threshold samples is one candidate beat (0-based
    # indexes, inclusive bounds)
    rising = np.flatnonzero(np.diff(np.concatenate([[0], p])) == 1)  # rising edges
    falling = np.flatnonzero(np.diff(np.concatenate([p, [0]])) == -1)  # falling edges

    # Pair the edges (p is padded with zeros, so they normally pair already)
    if rising.size == falling.size - 1:
        rising = np.concatenate([[0], rising])
    elif rising.size == falling.size + 1:
        falling = np.concatenate([falling, [N - 1]])

    # R-peak of each candidate: extremum of the input data within its bump
    peak_indexes = np.zeros(rising.size, dtype=int)
    width = np.zeros(rising.size)
    for i in range(rising.size):
        bump = data[rising[i]:falling[i] + 1]
        k = np.argmax(bump) if flag else np.argmin(bump)
        peak_indexes[i] = k + rising[i]
        width[i] = falling[i] - rising[i]

    # Beat-to-beat rules of Pan and Tompkins (1985): refractory period and T-wave rejection by
    # the maximal slope of the band-passed signal
    if rules is not None and peak_indexes.size > 0:
        lockout = rules[0] * fs  # samples
        t_window = rules[1] * fs  # samples
        slope = np.zeros(rising.size)
        for i in range(rising.size):
            slope[i] = np.max(np.abs(z[rising[i]:falling[i] + 1]))
        keep = [0]
        for i in range(1, peak_indexes.size):
            dt = peak_indexes[i] - peak_indexes[keep[-1]]
            if dt < lockout:
                continue  # refractory period after the last beat
            if dt < t_window and slope[i] < 0.5 * slope[keep[-1]]:
                continue  # T wave: slower than the beat before it (Pan and Tompkins 1985)
            keep.append(i)
        peak_indexes = peak_indexes[keep]
        width = width[keep]

    peaks = np.zeros(N)
    peaks[peak_indexes] = 1
    return peaks, peak_indexes, width


def _refractory_rules(refractory):
    """(lockout_s, t_window_s) of the refractory option.

    True gives the published values (0.200, 0.360) s, False gives None (rules off); a pair of
    finite non-negative values is used as given, and anything else raises ValueError.
    """
    if isinstance(refractory, (bool, np.bool_)):
        if refractory:
            return (0.200, 0.360)  # s: Pan and Tompkins 1985
        return None
    r = np.asarray(refractory, dtype=float).ravel()
    if r.size != 2 or not np.all(np.isfinite(r)) or np.any(r < 0):
        raise ValueError("refractory must be None, False, True or (lockout_s, t_window_s) with finite values >= 0")
    return float(r[0]), float(r[1])
