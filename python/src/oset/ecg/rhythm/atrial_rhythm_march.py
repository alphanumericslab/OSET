"""
atrial_rhythm_march - The regular atrial rhythm ('marching out' the P waves) that
best explains a set of detected atrial events, allowing P waves hidden in the QRS
complexes, ST segments and T waves, and ignoring spurious detections.

'The hidden P waves can be found by measuring the regularity of the atrial rhythm
(the P-P interval)' (Emory report, p. 93); 'Measure the P-P interval. The P-P interval is
regular in all the blocks. If you measure the P-P interval, you will be able to track
the P waves' (Emory report, p. 94). The function does with the detected events what the
reader does with calipers:

1. Candidate atrial cycles: every difference between two events divided by
   k = 1 .. `max_divisor`, within `pp_range_ms`, rounded to an even number of
   samples; a cycle that rounds to 0 samples (fs below about 3.3 Hz with the
   default 300 ms) is dropped, as the march could not advance.
2. For every cycle T and every event taken as the anchor, march forward and backward:
   the next P wave is expected one cycle after the previous one (the previous hit,
   or the previous expected position when it was missed, so that a slow drift of the
   rate is followed); the nearest event beyond the previous position within the
   tolerance (`tol_pct` of T, at least `tol_min_ms`) is a hit (so that every step
   advances, also for a tolerance at or above the cycle), else the position is a miss, excused when it lies
   in `hidden` (where a P wave can be hidden) or within `edge_ms` of the ends of the
   record (where the detector does not look).
3. Score = hits - `excused_cost` x excused misses - `miss_cost` x unexcused misses
   - `extra_cost` x events off the rhythm (so that a rhythm at a multiple of the true
   cycle, through every other P wave, does not win); the best (cycle, anchor) wins.
4. Accepted when the hits number at least `min_hits` and `min_hit_share` of the grid
   positions, the events on the rhythm at least `min_event_share` of all events, the
   unexcused misses at most `max_miss_share` of the positions (at least one allowed),
   and every cycle of consecutive hits lies within the tolerance of their
   median (the constant rate of sinus rhythm, 'varies by < 0.16sec or < 10%',
   Emory report, p. 60).

Event times and grid positions are 0-based samples at `fs` (Hz); durations are in ms.
Fewer than two events give no rhythm (not accepted, cycle NaN).

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: `hidden` must have n_samples samples (ValueError; a shorter mask was indexed out of range or clipped
        silently); comments and help text
    2026: Candidate cycles below 2 samples (a cycle rounded to 0 at a very low fs) are dropped; the march never
        advanced with them and the call hung; in MATLAB, no candidate cycle gives no rhythm (the cycle loop ran once
        on an empty cycle and errored)
    2026 (v5.1.0): A hit must lie beyond the previous position in the marching direction: with a tolerance at or
        above the cycle (tol_pct >= 100, or tol_min_ms or the lower bound of pp_range_ms such that tol_min_ms >= a
        candidate cycle) the nearest event could be the one the step started from and the call never returned;
        results unchanged where the tolerance is below the cycle

Authors:
    Reza Sameni, 2026

References:
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis
    (Emory report, 2016), pp. 60, 93-94 (constant PP interval; hidden P waves found
    from the regularity of the atrial rhythm).
    Kusumoto FM, Schoenfeld MH, Barrett C, et al. 2018 ACC/AHA/HRS Guideline on the
    Evaluation and Management of Patients With Bradycardia and Cardiac Conduction
    Delay. Circulation 2019;140:e382-e482. doi:10.1161/CIR.0000000000000628 (Table 3:
    second-degree blocks defined on 'P waves with a constant rate').
    No published source gives the cycle range, the tolerances, the costs or the
    acceptance limits; they are parameters.
    Page numbers are PDF page indices.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _march(t, anchor, T, tol, n, hidden, edge):
    """March a rhythm of cycle T from the event t[anchor], forward and backward to the record ends.

    Returns the grid positions sorted by time as (sample, index of the hitting event or -1 for a miss, excused);
    `tol` is the hit tolerance (samples), `n` the record length, `hidden` the per-sample mask of positions where a
    P wave may be hidden (or None) and `edge` the excused distance from the record ends (samples)."""
    out = [(float(t[anchor]), int(anchor), False)]
    # Step one cycle at a time from the anchor, forward then backward, until the record ends.
    for direction in (1, -1):
        prev = float(t[anchor])
        while True:
            e = prev + direction * T
            if e < 0 or e >= n:
                break
            d = np.abs(t - e)
            # Only an event beyond the previous position can be the next P wave: every step advances (with a
            # tolerance at or above the cycle the nearest event could be the one the step started from).
            d[direction * (t - prev) <= 0] = np.inf
            j = int(np.argmin(d))
            # A hit: the next step starts from the event itself, so a slow drift of the rate is followed.
            if d[j] <= tol:
                out.append((float(t[j]), j, False))
                prev = float(t[j])
            else:
                # A miss, excused where a P wave can be hidden or near the ends, where the detector does not look.
                k = int(np.round(e))  # may round to n; clipped for `hidden`
                exc = bool((hidden is not None and hidden[min(max(k, 0), n - 1)]) or k < edge or k >= n - edge)
                out.append((e, -1, exc))
                prev = e
    out.sort(key=lambda v: v[0])
    return out


def atrial_rhythm_march(times, fs, n_samples, hidden=None, pp_range_ms=(300.0, 2000.0), max_divisor=3,
                        tol_pct=10.0, tol_min_ms=40.0, edge_ms=100.0, excused_cost=0.25, miss_cost=2.0,
                        extra_cost=0.5, min_hits=3, min_hit_share=0.5, min_event_share=0.6, max_miss_share=0.15):
    """The regular atrial rhythm through a set of detected atrial events (see the module text for the method).

    Parameters
    ----------
    times : array_like
        0-based samples of the detected atrial events (e.g. P onsets), any order.
    fs : float
        Sampling frequency (Hz).
    n_samples : int
        Length of the record (samples).
    hidden : array_like of bool, optional
        Per sample, True where a P wave may be hidden and not detected (QRS complexes, ST
        segments, T waves); `n_samples` long (ValueError otherwise).
    pp_range_ms : tuple of float, optional
        Range of the atrial cycle. Default (300, 2000) (200 to 30 per minute, below the
        flutter band).
    max_divisor : int, optional
        Event differences are divided by 1 .. this for the candidate cycles. Default 3.
    tol_pct, tol_min_ms : float, optional
        Tolerance of an expected position (% of the cycle, at least tol_min_ms), and the
        largest deviation of a cycle of consecutive hits from their median. Defaults 10, 40.
    edge_ms : float, optional
        Misses within this distance of the ends are excused. Default 100.
    excused_cost, miss_cost, extra_cost : float, optional
        Score cost of an excused miss, of an unexcused miss and of an event off the rhythm.
        Defaults 0.25, 2, 0.5.
    min_hits, min_hit_share, min_event_share, max_miss_share : optional
        Acceptance limits (see the module text). Defaults 3, 0.5, 0.6, 0.15.

    Returns
    -------
    out : dict
        "accepted" (bool), "cycle_ms" (median cycle of consecutive hits, or NaN),
        "grid" (ndarray of the grid positions, samples), "event" (per grid position the
        index of the event that hits it in the sorted `times`, -1 for a miss), "hidden"
        (per grid position True for an excused miss), "on_grid" (bool per sorted event:
        it hits the grid), "times" (the sorted events), "hits", "misses", "excused",
        "score" (-inf when there is no rhythm: fewer than two events, or no candidate
        cycle in `pp_range_ms`).

    Examples
    --------
    Sinus P waves at 800 ms (fs = 500 Hz) with one P wave hidden in a T wave, as in 2:1 block:

    >>> import numpy as np
    >>> fs, n = 500.0, 5000
    >>> p = np.arange(200, 4800, 400)                 # P onsets every 800 ms
    >>> hidden = np.zeros(n, bool); hidden[p[5] - 50:p[5] + 50] = True
    >>> out = atrial_rhythm_march(np.delete(p, 5), fs, n, hidden=hidden)
    >>> bool(out["accepted"]), out["cycle_ms"], out["excused"]
    (True, 800.0, 1)
    """
    t = np.sort(np.asarray(times, dtype=float).ravel())
    n = int(n_samples)
    hid = None if hidden is None else np.asarray(hidden, dtype=bool).ravel()
    if hid is not None and hid.size != n:
        raise ValueError(f"atrial_rhythm_march: hidden has {hid.size} samples, n_samples is {n}")
    res = {"accepted": False, "cycle_ms": np.nan, "grid": np.zeros(0), "event": np.zeros(0, int),
           "hidden": np.zeros(0, bool), "on_grid": np.zeros(t.size, bool), "times": t, "hits": 0, "misses": 0,
           "excused": 0, "score": -np.inf}
    # One event has no cycle.
    if t.size < 2:
        return res
    # Step 1: candidate cycles (samples), every event difference divided by 1 .. max_divisor within the PP range,
    # rounded to the nearest even number of samples. A cycle below 2 samples (0) is dropped: the march would not
    # advance.
    lo, hi = (v * fs / 1000.0 for v in pp_range_ms)
    edge = int(np.round(edge_ms * fs / 1000.0))
    cyc = set()
    for i in range(t.size):
        for j in range(i + 1, t.size):
            d = t[j] - t[i]
            for k in range(1, max_divisor + 1):
                if lo <= d / k <= hi:
                    c = int(np.round(d / k / 2.0)) * 2
                    if c >= 2:
                        cyc.add(c)
    # Steps 2 and 3: march every candidate cycle from every anchor and score it. Distinct events on the grid are
    # counted for the extra cost (an event may hit two positions). On a tie the first (shortest cycle, earliest anchor)
    # is kept.
    best = None
    for T in sorted(cyc):
        tol = max(tol_pct / 100.0 * T, tol_min_ms * fs / 1000.0)
        for a in range(t.size):
            g = _march(t, a, float(T), tol, n, hid, edge)
            hits = sum(1 for _, j, _ in g if j >= 0)
            exc = sum(1 for _, j, x in g if j < 0 and x)
            mis = sum(1 for _, j, x in g if j < 0 and not x)
            nhit = len({j for _, j, _ in g if j >= 0})
            sc = hits - excused_cost * exc - miss_cost * mis - extra_cost * (t.size - nhit)
            if best is None or sc > best[0] + 1e-9:  # better by more than rounding; a tie keeps the first
                best = (sc, T, g, hits, exc, mis)
    if best is None:
        return res
    sc, T, g, hits, exc, mis = best
    grid = np.array([v[0] for v in g])
    ev = np.array([v[1] for v in g], dtype=int)
    hd = np.array([v[1] < 0 and v[2] for v in g], dtype=bool)
    on = np.zeros(t.size, bool)
    on[ev[ev >= 0]] = True  # -1: a miss
    # Step 4: the cycles between consecutive hits, their median (the nominal cycle when no two hits are consecutive),
    # and whether each lies within the tolerance of that median.
    cons = [grid[i + 1] - grid[i] for i in range(grid.size - 1) if ev[i] >= 0 and ev[i + 1] >= 0]
    cyc_ms = float(np.median(cons)) * 1000.0 / fs if cons else float(T) * 1000.0 / fs
    tol_c = max(tol_pct / 100.0 * np.median(cons), tol_min_ms * fs / 1000.0) if cons else 0.0
    var_ok = (not cons) or bool(np.all(np.abs(np.asarray(cons) - np.median(cons)) <= tol_c))
    # Acceptance limits; at least one unexcused miss is always allowed.
    m = grid.size
    acc = bool(hits >= min_hits and hits >= min_hit_share * m and on.sum() >= min_event_share * t.size
               and mis <= max(1.0, max_miss_share * m) and var_ok)
    res.update({"accepted": acc, "cycle_ms": cyc_ms, "grid": grid, "event": ev, "hidden": hd, "on_grid": on,
                "hits": int(hits), "misses": int(mis), "excused": int(exc), "score": float(sc)})
    return res
