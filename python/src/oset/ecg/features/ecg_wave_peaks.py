"""
ecg_wave_peaks - Separate peaks inside one ECG wave on one side of a reference level: how often the wave changes
direction without leaving its side (e.g. a notched R wave has two peaks), with their times and amplitudes.

    n, times, amps = ecg_wave_peaks(ecg, fs, start, end, sign=1, ref=None, min_dip=0.0, absent=False)

A peak is a local extreme of the piecewise-linear signal on the side `sign` (+1 above the level, -1 below). Two
neighbouring peaks are separate when the signal between them comes back towards the level by more than
`min_dip` (amplitude unit) from the lower of the two; otherwise they are one peak (the higher one; the smallest
dip is merged first). A flat top is one peak, at its first knot. The wave's bounds are given, never searched for.

Differs from oset.ecg.morphology.wave_notches (kept apart on purpose): this counts the separate peaks of a wave
and reads their amplitudes, merging peaks whose dip is at most min_dip; wave_notches describes the notches (depth,
the two maxima, interval), slurs (slope ratio) and plateau of a wave with its own thresholds, on whole samples.

With min_dip=0 every true change of direction separates two peaks. Which smallest dip counts is the caller's
choice. Bounds and peak times are 0-based sample indexes; amplitudes are in the unit of `ecg`.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/more_wavepeaks.py)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/more_wavepeaks.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import itertools

import numpy as np

from ._piecewise import as_signal, breakpoints, level, level_at, sample, window


def _peaks(x, t0, t1, lvl, sign, min_dip):
    """[(sample index, value against the level x sign)] of the separate peaks on the side `sign`, in time order."""
    # Work on (signal - level) x sign, so the peaks on either side are maxima.
    pts = breakpoints(t0, t1)
    v = [(sample(x, t) - level_at(lvl, t)) * sign for t in pts]
    # Candidates: local maxima on the knots that lie on the side `sign` (v > 0); a run of equal values (a flat top)
    # is one maximum, at its first knot; a window of one knot has no peak.
    cand = []
    n = len(v)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and v[j + 1] == v[i]:
            j += 1
        left_lower = i == 0 or v[i - 1] < v[i]
        right_lower = j == n - 1 or v[j + 1] < v[i]
        if left_lower and right_lower and v[i] > 0 and n > 1:
            cand.append(i)
        i = j + 1
    # Merge neighbours, the smallest dip first, while that dip (from the lower of the two peaks down to the valley
    # between them) is at most min_dip; the merged peak is the higher one (the earlier one on a tie). Merging the
    # smallest dip first makes the result independent of the order in which neighbours are visited.
    while len(cand) > 1:
        dips = [min(v[a], v[b]) - min(v[a:b + 1]) for a, b in itertools.pairwise(cand)]
        k = min(range(len(dips)), key=dips.__getitem__)
        if dips[k] > min_dip:
            break
        a, b = cand[k], cand[k + 1]
        cand[k:k + 2] = [a if v[a] >= v[b] else b]
    return [(pts[i], v[i]) for i in cand]


def ecg_wave_peaks(ecg, fs, start, end, sign=1, ref=None, min_dip=0.0, absent=False):
    """Separate peaks of one ECG wave.

    Parameters
    ----------
    ecg : array_like
        One lead (a vector), e.g. an average beat.
    fs : float
        Sampling frequency (Hz); kept for the common signature of the wave functions.
    start, end : float
        Sample indexes (0-based, may be fractional; NaN = not delineated) of the wave's bounds.
    sign : {1, -1}
        The side of the level: +1 above, -1 below.
    ref : None, float or array_like, optional
        Reference level: None (zero), a constant, or the line (v0, t0, slope) of ecg_reference_level(kind="line").
    min_dip : float
        Smallest dip (amplitude unit, >= 0) that separates two peaks.
    absent : bool
        True when the wave is absent (looked for, not there): 0 peaks. Default False.

    Returns
    -------
    n_peaks : float
        Number of separate peaks; 0 for an absent wave; NaN for a NaN bound or level (not delineated), or a
        window outside the signal or reversed.
    times : ndarray
        Sample indexes of the peaks, in time order.
    amps : ndarray
        Amplitudes of the peaks, signed, against the level (the n-th peak of a notched wave is amps[n - 1]).

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/more_wavepeaks.py (count_peaks, nth_peak).

    See Also
    --------
    oset.ecg.morphology.wave_notches : notches of a wave.
    oset.ecg.features.ecg_qrs_wave_labels : the waves of a complex.

    Examples
    --------
    Peaks of the R wave of an average beat (uV) above its isoelectric level; dips of 30 uV or less do not split the
    wave, so a notched R with a deeper notch gives two peaks:

    >>> n, times, amps = ecg_wave_peaks(beat, fs, r_on, r_off, sign=1, ref=iso_level,
    ...                                 min_dip=30.0)  # doctest: +SKIP
    """
    # Arguments that have no meaningful reading are errors, not NaN results
    if sign not in (1, -1):
        raise ValueError("sign must be +1 (above the level) or -1 (below it)")
    if min_dip < 0:
        raise ValueError("min_dip must not be negative")
    empty = np.zeros(0)
    # An absent wave has no peak (0); a missing bound or level, or an unusable window, is not measured (NaN).
    if absent:
        return 0.0, empty, empty
    x = as_signal(ecg)
    lvl = level(ref)
    w = window(x, start, end)
    if lvl is None or not isinstance(w, tuple):
        return float("nan"), empty, empty
    peaks = _peaks(x, w[0], w[1], lvl, sign, min_dip)
    # Amplitudes back to signed values against the level (undo the sign flip).
    return (float(len(peaks)), np.array([t for t, _ in peaks], dtype=float),
            np.array([v * sign for _, v in peaks], dtype=float))
