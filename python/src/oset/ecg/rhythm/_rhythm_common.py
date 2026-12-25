"""
Helpers shared by the rhythm functions from ecg-diagnosis (rr_interval_series, ecg_rate, p_qrs_pairing,
rhythm_regularity). Not part of the public API.

Event times are sample indexes (0-based) at the sampling frequency fs (Hz); intervals are in ms. An interval belongs
to the event that ends it.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/rhythm.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/rhythm.py (_keep, the
    interval loops of rr_series and event_intervals, the median of rr_ratio, rate, p_per_rr).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

MS_PER_S = 1000.0  # ms per s
MS_PER_MIN = 60000.0  # ms per minute
NAN = float("nan")


def check_fs(fs):
    """fs as a float; a ValueError naming fs when it is None or not positive."""
    if fs is None:
        raise ValueError("fs (the sampling frequency in Hz) is required")
    fs = float(fs)
    # "not fs > 0" also rejects a NaN fs.
    if not fs > 0:
        raise ValueError(f"fs must be positive, got {fs}")
    return fs


def vec(x):
    """A sequence as a list of floats (empty for None)."""
    return [] if x is None else [float(v) for v in np.asarray(x, dtype=float).ravel()]


def series(pairs):
    """(values, index) vectors of (index, value) pairs: float values, integer indexes."""
    return (np.array([v for _, v in pairs], dtype=float), np.array([i for i, _ in pairs], dtype=int))


def keep_flags(keep, n):
    """One bool per beat from `keep` (all True for None); a ValueError when `keep` does not have n items."""
    if keep is None:
        return [True] * n
    keep = list(np.asarray(keep).ravel())
    if len(keep) != n:
        raise ValueError(f"keep has {len(keep)} items for {n} beats")
    return [bool(k) for k in keep]


def intervals(fs, t, keep=None):
    """[(index, interval in ms)] between successive kept events; the interval goes with the event that ends it."""
    k = keep_flags(keep, len(t))
    # An interval is kept only when both of its events are kept.
    return [(i, (t[i] - t[i - 1]) * MS_PER_S / fs) for i in range(1, len(t)) if k[i] and k[i - 1]]


def median(vals):
    """Median of a non-empty list: the middle value, or the mean of the two middle values for an even count."""
    s, n = sorted(vals), len(vals)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0


def rate(v):
    """60000 / interval (bpm); NaN for a missing or non-positive interval."""
    return NAN if math.isnan(v) or v <= 0 else MS_PER_MIN / v


def p_per_rr(p, r):
    """[(beat, number of P times after the previous R and up to this one)] for every beat after the first."""
    # Half-open window (r[i-1], r[i]]: a P time equal to an R time counts for the beat at that R.
    return [(i, sum(1 for q in p if r[i - 1] < q <= r[i])) for i in range(1, len(r))]
