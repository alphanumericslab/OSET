"""
peak_det_adaptive_hr - R-peak detection by a sliding-window extremum search
with a heart-rate adaptive width.

Revision History:
    2021: First release
    2023: Renamed from deprecated version PeakDetectionAdaptiveHR
    2026: Python port (0-based indexes). Custom thresholds [th, th2] are used;
        the edge search windows are clipped to the signal length; the half
        windows are computed from the rate in beats per sample with a 1e-9
        flooring tolerance (MATLAB and Python differed by one peak at
        fs = 1000.3 Hz); fewer than two first-round peaks fall back to the
        given rate ff (was an index error).

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters.baseline_sliding_window import baseline_sliding_window


def _extrema(x, rngs, flag):
    """Mark the samples that are the extremum of a window centered on them.

    Sample ``j`` is marked when it equals the maximum (``flag`` true) or the
    minimum of ``x`` over ``j-r : j+r``, with a per-sample half width
    ``r = rngs[j]``. Near the edges, where the centered window does not fit, the
    first ``2*r`` or the last ``2*r + 1`` samples are searched instead (the
    MATLAB window logic, clipped to the record). Returns a 0/1 float array.
    """
    N = len(x)
    out = np.zeros(N)
    pick = np.max if flag else np.min
    for j in range(N):
        r = int(rngs[j])
        j1 = j + 1  # MATLAB sample number, to keep the MATLAB edge conditions
        if r < j1 < N - r:
            seg = x[j1 - r - 1:j1 + r]
        elif j1 > r:
            seg = x[max(N - 2 * r - 1, 0):N]
        else:
            seg = x[:2 * r]
        if pick(seg) == x[j]:
            out[j] = 1
    return out


def peak_det_adaptive_hr(x, ff, fs, flag=None, thresholds=None, rejection_threshold=None):
    """R-peak detection by a sliding-window extremum search with a heart-rate adaptive width.

    Detects R-peaks as the samples that are the largest (or smallest) value
    within a window centered on them, in two rounds:

    1. A fixed half window of ``th`` beat periods, ``rng = floor(th*fs/ff)``
       samples, computed from the approximate beat rate ``ff``. Every sample
       that is the extremum of ``x`` over ``j-rng : j+rng`` is a candidate peak.
    2. The RR intervals between the first-round peaks are smoothed (a
       3-sample moving median followed by a 3-sample moving mean, which
       removes isolated missed or extra beats), converted to a local rate in
       beats per sample and linearly interpolated over all samples. The
       search is repeated with a half window of ``th2`` local beat periods, so
       that the window follows heart-rate changes along the record.

    Finally, peaks whose absolute amplitude is below ``rejection_threshold``
    times the absolute median peak amplitude are rejected as T-waves or noise
    spikes. Near the record edges, where a centered window does not fit, the
    extremum is searched over the first ``2*rng`` or the last ``2*rng + 1``
    samples (clipped to the record). With the defaults (th = 0.5, th2 = 0.8)
    two detected peaks are at least about 0.8 RR intervals apart.

    Parameters
    ----------
    x : array_like
        ECG signal, vector of length N (any orientation), baseline wander
        removed (any amplitude unit: the thresholds are relative).
    ff : float
        Approximate heart rate in Hz (beats per second, e.g. 1.2 for 72 bpm).
    fs : float
        Sampling frequency in Hz (any positive real value).
    flag : int, optional
        1 to detect positive peaks, 0 for negative peaks. Default (None):
        positive if ``abs(max(x)) > abs(min(x))``, negative otherwise.
    thresholds : array_like of 2, optional
        Half-window widths ``[th, th2]`` of the first and second rounds, as
        fractions of the beat period (default [0.5, 0.8]).
    rejection_threshold : float, optional
        Peaks with ``abs(x)`` below this fraction of the absolute median peak
        amplitude are removed (default 0.3).

    Returns
    -------
    peaks : ndarray, shape (N,)
        Binary impulse train of the detected R-peaks (float 0/1).
    peak_indexes : ndarray of int
        Sample indexes (0-based) of the detected R-peaks.

    Notes
    -----
    - Remove the baseline wander before detection; the extremum search and the
      amplitude rejection assume a zero-mean baseline.
    - If the first round finds fewer than two peaks (no RR interval), the
      second round uses the given rate ``ff`` over the whole record.
    - The half windows are floored with a 1e-9 tolerance so that a width that
      is exactly an integer number of samples is not decided by rounding.
    - A sample is a peak if it equals the window extremum, so a flat
      (saturated) top can give several adjacent peaks.

    Examples
    --------
    R-peaks of a baseline-corrected ECG sampled at 1 kHz, heart rate ~1.2 Hz:

    >>> peaks, idx = peak_det_adaptive_hr(ecg, 1.2, 1000.0)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()
    N = len(x)
    # Optional inputs; the default polarity follows the dominant extremum of x
    if flag is None:
        flag = int(abs(np.max(x)) > abs(np.min(x)))
    th, th2 = 0.5, 0.8
    if thresholds is not None and np.size(thresholds) > 0:
        th, th2 = np.asarray(thresholds, dtype=float).ravel()[:2]
    rej = 0.3 if rejection_threshold is None else rejection_threshold
    rng0 = int(np.floor(th * fs / ff + 1e-9))  # half window: th beats, in samples
    # First round: extremum over a fixed half window of th beat periods
    peaks0 = _extrema(x, np.full(N, rng0), flag)
    II = np.flatnonzero(peaks0) + 1  # MATLAB sample numbers
    # Local heart rate from the first-round peaks: the RR intervals are smoothed
    # by a 3-sample median (isolated missed or extra beats) and a 3-sample mean
    if len(II) < 2:  # no RR interval: use the given heart rate
        r_interp = np.full(N, ff / fs)
    else:
        rr = np.diff(II).astype(float)  # in samples
        rr2 = baseline_sliding_window(baseline_sliding_window(rr, 3, "md"), 3, "mn")
        r = list(1 / np.concatenate([rr2[:1], rr2]))  # local rate (beats per sample) at the peaks II
        # Extend the rate to the first and last samples, so that it can be
        # interpolated over the whole record
        II = list(II)
        if II[0] > 1:
            II = [1] + II
            r = [np.mean(r[:2])] + r
        if II[-1] < N:
            II = II + [N]
            r = r + [np.mean(r[-2:])]
        r_interp = np.interp(np.arange(1, N + 1), II, r)
    rng2 = np.floor(th2 / r_interp + 1e-9)  # half window: th2 local beats, in samples
    # Second round: same extremum search with the local, rate-adaptive half window
    peaks = _extrema(x, rng2, flag)
    # Reject low-amplitude peaks (T-waves, noise spikes) relative to the median
    # R-peak amplitude
    I = np.flatnonzero(peaks)
    med = np.median(x[I])
    peaks[I[np.abs(x[I]) < rej * abs(med)]] = 0
    return peaks, np.flatnonzero(peaks)
