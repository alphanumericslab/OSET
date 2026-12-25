"""
rhythm_repeat_period - Repeat period of a beat series: the smallest period p (1 to max_period) with which the
series repeats within a tolerance (period 1: constant, 2: alternating long-short, 3: a cycle of three).

    p = rhythm_repeat_period(values, tol, max_period, min_cycles=2)

Every value agrees within `tol` with all the values a whole number of periods away (for each phase of the cycle the
largest minus the smallest value is at most `tol`). A period counts only when the series holds at least
`min_cycles` full cycles of it. NaN when no period fits or the series has fewer than `min_cycles` values.
The values are taken in their order in the series; gaps in the beat index are not looked at. The tolerance and the
longest period are the caller's choice and have no default.

The period is a number of values (beats); the tolerance is in the unit of the series (e.g. ms for RR intervals).

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/more_seriesperiod.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/more_seriesperiod.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

MIN_CYCLES = 2  # cycles: default of more_seriesperiod.repeat_period


def _fits_period(values, period, tol):
    """True when, for every phase of the cycle, the values `period` apart span at most `tol`."""
    for r in range(period):
        phase = values[r::period]
        if len(phase) > 0 and max(phase) - min(phase) > tol:
            return False
    return True


def rhythm_repeat_period(values, tol, max_period, min_cycles=MIN_CYCLES):
    """Smallest repeat period of a series.

    Parameters
    ----------
    values : array_like
        The series (e.g. RR intervals in ms), in beat order.
    tol : float
        Largest spread of a phase, in the series unit (>= 0).
    max_period : int
        Longest period looked for (>= 1).
    min_cycles : int
        Fewest full cycles a period must have in the series (default 2).

    Returns
    -------
    period : float
        The period in beats; NaN when none fits or the series is too short.

    See Also
    --------
    oset.ecg.rhythm.rhythm_runs

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/more_seriesperiod.py (fits_period, repeat_period).
    """
    if max_period < 1 or min_cycles < 1:
        raise ValueError("max_period and min_cycles must be at least 1")
    if tol < 0:
        raise ValueError("tol must not be negative")
    v = [float(a) for a in np.asarray(values, dtype=float).ravel()]
    # Too short to compare even period 1 over min_cycles values.
    if len(v) < min_cycles:
        return float("nan")
    # Smallest period first, so a constant series reads as period 1 rather than any multiple of it.
    for p in range(1, max_period + 1):
        if len(v) < p * min_cycles:
            break  # longer periods have fewer than min_cycles full cycles too
        if _fits_period(v, p, tol):
            return float(p)
    return float("nan")
