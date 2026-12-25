"""
rhythm_runs - Runs in per-beat sequences of an ECG record, as (first beat, length) pairs: runs of consecutive
flagged beats, repeating cycles (every n-th beat flagged: bigeminy, trigeminy), monotone runs of a series (e.g.
lengthening PR), and runs followed by a flagged beat.

    starts, lengths = rhythm_runs(flags, kind="flags")
    starts, cycles = rhythm_runs(flags, kind="repeating", period=2)

Counts are NumPy one-liners on the output: the number of runs of length 2 to 4
``np.count_nonzero((lengths >= 2) & (lengths <= 4))``, the longest run ``lengths.max(initial=0)``, the cycles of
the repeating stretches ``cycles.sum()``, the number of flagged beats ``np.count_nonzero(flags)``, the most
frequent value of a series ``vals[np.argmax(counts)]`` with ``vals, counts = np.unique(x, return_counts=True)``
(the smallest on ties), the number of distinct labels ``np.unique(labels).size``.

No threshold is applied and nothing here knows a beat's origin: what is flagged is the caller's choice. E.g. kind
"monotone" on per-beat PR intervals finds the runs that lengthen beat after beat, and kind "followed_by" keeps
those followed by a flagged beat (e.g. one that arrives after a long RR interval). Beats are 0-based indexes in the
per-beat sequence; a run is (first beat, length), the length in beats (cycles for kind "repeating", values for
kind "monotone").

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/rhythm.py and more_beatpatterns.py)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/rhythm.py and
    more_beatpatterns.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

KINDS = ("flags", "repeating", "monotone", "followed_by")
REPEATING_MIN_CYCLES = 1  # cycles: default of kind "repeating" (rhythm.repeating); 1 is no restriction
MIN_PERIOD = 2  # beats: the shortest cycle of kind "repeating"


def _pairs(found):
    """(starts, lengths) integer vectors of a list of (start, length) pairs."""
    return (np.array([s for s, _ in found], dtype=int), np.array([n for _, n in found], dtype=int))


def _runs(flags):
    """Runs of consecutive True as (start, length)."""
    out, start = [], None
    # A False sentinel at the end closes a run that reaches the last beat.
    for i, f in enumerate([*flags, False]):
        if f and start is None:
            start = i
        elif not f and start is not None:
            out.append((start, i - start))
            start = None
    return out


def _repeating(f, period, min_cycles):
    """Stretches of whole cycles (period - 1 unflagged beats, then a flagged one) as (start, cycles)."""
    out, i, n = [], 0, len(f)

    # A cycle starts at j when it fits in the sequence, its first period - 1 beats are unflagged and its last flagged.
    def cycle_at(j):
        return j + period <= n and not any(f[j:j + period - 1]) and f[j + period - 1]

    # Scan beat by beat; at a cycle, take every following cycle and jump past them, so stretches do not overlap.
    while i < n:
        if cycle_at(i):
            start, cycles = i, 0
            while cycle_at(i):
                cycles += 1
                i += period
            if cycles >= min_cycles:
                out.append((start, cycles))
        else:
            i += 1
    return out


def _monotone(values, index, increasing, tol):
    """Runs of at least two consecutive values, each step rising (falling) by more than tol, as (first beat, n).

    A run needs at least one step (two values); 'more than tol' makes tol the smallest change counted (0: strictly
    rising or falling). Runs do not overlap, so each beat counts once."""
    out, start, length = [], None, 0
    # A step continues the run only between consecutive beats (index differs by 1) and when it exceeds tol.
    for k in range(len(values)):
        step_ok = (k > 0 and index[k] == index[k - 1] + 1
                   and ((values[k] - values[k - 1]) > tol if increasing else (values[k - 1] - values[k]) > tol))
        if step_ok:
            length += 1
        else:
            # Close the current run (one value is no run) and start a new one at this value.
            if start is not None and length >= 2:
                out.append((index[start], length))
            start, length = k, 1
    # The run still open at the end of the series.
    if start is not None and length >= 2:
        out.append((index[start], length))
    return out


def rhythm_runs(x, kind="flags", period=2, min_cycles=REPEATING_MIN_CYCLES, index=None, increasing=True, tol=0.0,
                runs=None):
    """Runs of per-beat sequences.

    Parameters
    ----------
    x : array_like
        Per-beat flags (bool) for kinds "flags", "repeating" and "followed_by" (the flags of the beat after a
        run); the series values for kind "monotone".
    kind : {"flags", "repeating", "monotone", "followed_by"}
        "flags": runs of consecutive True; "repeating": stretches where every `period`-th beat is flagged and the
        beats between are not (one cycle: period - 1 unflagged beats, then a flagged one), of at least
        `min_cycles` cycles, not overlapping, as (start, cycles); "monotone": runs of consecutive beats (`index`
        differs by 1) over which the series rises (`increasing`) or falls by more than `tol`, of at least two
        values, as (first beat, number of values); "followed_by": the runs of `runs` whose next beat
        (start + length) is flagged in `x`.
    period : int
        Cycle length (beats, >= 2) of kind "repeating".
    min_cycles : int
        Fewest cycles of a stretch (kind "repeating", default 1: no restriction, any one cycle counts; the count a
        criterion prints is the caller's to give).
    index : array_like of int, optional
        Beat index of every value (kind "monotone"); default 0, 1, 2, ...
    increasing : bool
        Kind "monotone": rising (True) or falling runs.
    tol : float
        Kind "monotone": the smallest step, in the series unit.
    runs : tuple of array_like, optional
        (starts, lengths) of the runs for kind "followed_by" (from kinds "flags" or "monotone").

    Returns
    -------
    starts : ndarray of int
        First beat of every run.
    lengths : ndarray of int
        Its length in beats (cycles for kind "repeating", values for "monotone").

    See Also
    --------
    oset.ecg.rhythm.rhythm_repeat_period, oset.ecg.rhythm.rr_interval_series

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/rhythm.py (runs, count_true, count_runs, longest_run,
    repeating, repeating_cycles, repeating_stretches, monotone_runs) and more_beatpatterns.py
    (longest_repeating, runs_followed_by, count_runs_followed_by, longest_run_followed_by).
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    # Kind "monotone" reads numeric values; the other kinds read per-beat flags.
    if kind == "monotone":
        values = [float(v) for v in np.asarray(x, dtype=float).ravel()]
        idx = list(range(len(values))) if index is None else [int(i) for i in np.asarray(index).ravel()]
        if len(idx) != len(values):
            raise ValueError("index must have one item per value")
        return _pairs(_monotone(values, idx, increasing, tol))
    f = [bool(v) for v in np.asarray(x).ravel()]
    if kind == "flags":
        return _pairs(_runs(f))
    if kind == "repeating":
        if period < MIN_PERIOD:
            raise ValueError("period must be at least 2")
        return _pairs(_repeating(f, period, min_cycles))
    if runs is None:
        raise ValueError("kind 'followed_by' needs runs=(starts, lengths)")
    # Followed by: keep the runs whose next beat (start + length) exists and is flagged.
    run_list = [(int(s), int(k)) for s, k in zip(np.asarray(runs[0]).ravel(), np.asarray(runs[1]).ravel())]
    n = len(f)
    return _pairs([(s, k) for s, k in run_list if s + k < n and f[s + k]])
