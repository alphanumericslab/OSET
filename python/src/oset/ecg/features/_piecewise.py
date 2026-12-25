"""
Helpers for reading one ECG lead as a piecewise-linear signal (fractional sample indexes, 0-based) and for
reference levels (a constant, or a straight line v0 + slope (t - t0)). Not part of the public API.

Between samples the lead is a straight line, so a point may be a fractional sample index, and on a window the
signal is known exactly at its knots (the two ends and every whole sample index between them). A point or level
that is None or NaN is not measured.

Shared by ecg_wave_amplitude, ecg_wave_area, ecg_wave_slope, ecg_reference_level, ecg_qrs_wave_labels and ecg_wave_peaks
(from ecg-diagnosis, ecg_diagnosis/measure/_signal.py and levels.py, 2026).

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/_signal.py and levels.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/_signal.py (inside, sample,
    breakpoints) and levels.py (Level, zero, constant, resolve).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

MS_PER_S = 1000.0  # ms per s


def missing(x):
    """True for a point or value that is not measured: None or NaN. A non-numeric input raises TypeError."""
    if x is None:
        return True
    try:
        return math.isnan(float(x))
    except (TypeError, ValueError):
        raise TypeError(f"a number, NaN or None is expected, got {x!r}") from None


def as_signal(ecg):
    """The lead as a 1-D float array."""
    return np.asarray(ecg, dtype=float).ravel()


def inside(ecg, t):
    """True when the fractional sample index t lies on the signal."""
    return 0 <= t <= len(ecg) - 1


def sample(ecg, t):
    """The signal at fractional sample index t, by linear interpolation (t must be inside the signal)."""
    i = math.floor(t)
    # At the last sample there is no right neighbour to interpolate with.
    if i >= len(ecg) - 1:
        return float(ecg[len(ecg) - 1])
    frac = t - i
    if frac == 0:
        return float(ecg[i])  # on a whole sample: the stored value itself
    a, b = float(ecg[i]), float(ecg[i + 1])
    return a + (b - a) * frac


def breakpoints(t0, t1):
    """t0, every whole sample index strictly between, t1: the knots of the piecewise-linear signal on [t0, t1]."""
    out = [t0]
    k = math.floor(t0) + 1  # first whole sample index after t0
    while k < t1:
        out.append(float(k))
        k += 1
    if t1 > t0:
        out.append(t1)  # a zero-length window has the single knot t0
    return out


def level(ref):
    """A reference level as (v0, t0, slope): None is the signal's zero, a number a constant, and a sequence of
    three numbers (v0, t0, slope) the line of ecg_reference_level(kind='line'). None when the level is missing (NaN)."""
    if ref is None:
        return (0.0, 0.0, 0.0)
    r = np.asarray(ref, dtype=float).ravel()
    # One number: a constant level (slope 0, t0 irrelevant).
    if r.size == 1:
        return None if math.isnan(r[0]) else (float(r[0]), 0.0, 0.0)
    if r.size != 3:
        raise ValueError("ref must be None, a number or (v0, t0, slope)")
    return None if np.isnan(r).any() else (float(r[0]), float(r[1]), float(r[2]))


def level_at(lvl, t):
    """The reference level at sample index t (the line is extended beyond its points)."""
    return lvl[0] + lvl[2] * (t - lvl[1])


def window(ecg, start, end):
    """(t0, t1) for a usable window [start, end] on the signal, 'missing' for a missing bound, or None for a
    window outside the signal or reversed."""
    if missing(start) or missing(end):
        return "missing"
    t0, t1 = float(start), float(end)
    # Both bounds on the signal and in time order; a zero-length window (t0 == t1) is usable.
    if not (inside(ecg, t0) and inside(ecg, t1)) or t1 < t0:
        return None
    return t0, t1
