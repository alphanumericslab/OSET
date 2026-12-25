"""
rr_interval_series - Beat-interval series of an ECG record (ms, or a ratio): RR intervals, successive intervals of
events (e.g. PP), per-beat intervals between two points (PR, QRS, QT), and the RR ratio of every beat against a
reference RR.

    values, index = rr_interval_series(r_peaks, fs, kind="rr", keep=None)
    ratio, beat = rr_interval_series(r_peaks, fs, kind="rr_ratio", reference="median_before", window=3)

Positions are sample indexes (0-based) in the record; fs turns them into ms. A series is two vectors: the values and
the index of the beat (or event) each belongs to; an RR interval belongs to the beat that ends it. No threshold is
applied: whether a beat is premature is decided by the caller. Reducers are NumPy one-liners, e.g. the mean RR
``values.mean()``, the sample SD ``values.std(ddof=1)``, the range ``np.ptp(values)``.

Kind "rr_ratio" compares a beat's RR interval with its surroundings: the interval that ends at the beat (below 1:
the beat came early) or the one that starts at it (above 1: a pause after it), over the previous RR interval, a
running mean or median of the reference intervals before it, or the mean or median of all of them. `keep` (e.g.
the normal beats) limits the reference intervals to those between two kept beats. Beats with no reference (or a
zero reference) are left out of the series.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/rhythm.py); comments and help text
    2026: Kind "rr_ratio", reference "previous": the previous RR interval is a reference only when both of its beats
        are kept (else the beat is left out), as documented for `keep`

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/rhythm.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

from ._rhythm_common import MS_PER_S, check_fs, intervals, keep_flags, median, series, vec

KINDS = ("rr", "events", "beat", "rr_ratio")
REFERENCES = ("previous", "mean_before", "median_before", "mean_all", "median_all")


def rr_interval_series(x, fs, kind="rr", y=None, keep=None, which="preceding", reference="mean_before",
                       window=None):
    """Interval series of an ECG record.

    Parameters
    ----------
    x : array_like
        Kinds "rr" and "rr_ratio": the R peaks (sample indexes); "events": event times (e.g. P peaks); "beat": the
        first point of every beat (e.g. P onset; NaN = no such point in that beat).
    fs : float
        Sampling frequency (Hz).
    kind : {"rr", "events", "beat", "rr_ratio"}
        "rr": RR intervals (ms), only between two kept beats with `keep`; "events": successive intervals of `x`
        (ms), indexed by event; "beat": per beat y[i] - x[i] (ms), beats with a NaN point left out; "rr_ratio":
        per beat its RR interval (`which`) over a reference RR (`reference`, `window`).
    y : array_like, optional
        Kind "beat": the second point of every beat (e.g. QRS onset).
    keep : array_like of bool, optional
        One flag per beat: kinds "rr", "beat" (beats kept) and "rr_ratio" (reference intervals only between two
        kept beats; the interval considered may involve any beat).
    which : {"preceding", "following"}
        Kind "rr_ratio": the interval that ends at the beat (below 1: early) or starts at it (above 1: a pause).
    reference : {"previous", "mean_before", "median_before", "mean_all", "median_all"}
        Kind "rr_ratio": the RR interval before the one considered (only when both of its beats are kept; else the
        beat is left out); the mean / median of the reference intervals
        that end before it starts (the last `window` of them); or of all reference intervals.
    window : int, optional
        Kind "rr_ratio": number of reference intervals of a running reference; None: all of them (0 is an error).

    Returns
    -------
    values : ndarray
        The intervals (ms) or ratios.
    index : ndarray of int
        The beat (or event) index of each value.

    See Also
    --------
    oset.ecg.rhythm.hr_from_peaks : one heart rate from an impulse train (median or trimmed-mean RR).
    oset.ecg.rhythm.ecg_rate, oset.ecg.rhythm.rhythm_regularity

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/rhythm.py (rr_series, event_intervals, beat_intervals,
    rr_ratio).
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    fs = check_fs(fs)
    t = vec(x)
    if kind == "rr":
        return series(intervals(fs, t, keep))
    if kind == "events":
        return series(intervals(fs, t))
    # Per beat: second point minus first point; a NaN point (not found in that beat) drops the beat.
    if kind == "beat":
        e = vec(y)
        if len(t) != len(e):
            raise ValueError("x and y must have one point per beat")
        k = keep_flags(keep, len(t))
        return series([(i, (b - a) * MS_PER_S / fs) for i, (a, b) in enumerate(zip(t, e))
                       if k[i] and not (math.isnan(a) or math.isnan(b))])
    return _rr_ratio(fs, t, which, reference, window, keep)


def _rr_ratio(fs, r, which, reference, window, keep):
    """(ratio, beat) series of kind "rr_ratio" (see rr_interval_series).

    `r` are the R peaks (samples), `which` selects the interval considered (ending at or starting from the beat),
    `reference` and `window` the reference RR, and `keep` the beats whose intervals may serve as reference. Raises
    ValueError for an unknown `which` or `reference`, or a `window` below 1."""
    if which not in ("preceding", "following"):
        raise ValueError("which must be 'preceding' or 'following'")
    if reference not in REFERENCES:
        raise ValueError(f"reference must be one of {', '.join(REFERENCES)}")
    if window is not None and window < 1:
        raise ValueError("window must be a positive number of intervals, or None for all of them")
    n = len(r)
    k = keep_flags(keep, n)
    # RR intervals (ms) keyed by the beat that ends them; the reference intervals are those between two kept beats.
    rr = {i: (r[i] - r[i - 1]) * MS_PER_S / fs for i in range(1, n)}
    ref_ok = [i for i in rr if k[i] and k[i - 1]]
    ref_ok_set = set(ref_ok)

    # Mean or median of the reference intervals; None when there is none.
    def central(vals):
        if len(vals) == 0:
            return None
        return sum(vals) / len(vals) if reference.startswith("mean") else median(vals)

    pairs = []
    for beat in range(n):
        j = beat if which == "preceding" else beat + 1  # the interval considered ends at beat j
        if j not in rr:
            continue  # no such interval at the first (preceding) or last (following) beat
        if reference == "previous":
            # The RR interval before the one considered, only when it is a reference interval (both beats kept).
            ref = rr[j - 1] if (j - 1) in ref_ok_set else None
        elif reference.endswith("_all"):
            ref = central([rr[i] for i in ref_ok])
        else:
            # Running reference: the reference intervals that end before the interval considered starts.
            before = [rr[i] for i in ref_ok if i < j]
            ref = central(before[-window:] if window is not None else before)
        if ref is not None and ref != 0:  # no reference or a zero one: the beat is left out
            pairs.append((beat, rr[j] / ref))
    return series(pairs)
