"""
ecg_reference_level - Reference level of an ECG lead (the baseline an amplitude, area or wave split is measured
against): the signal at a point, its mean or median over a segment, or the straight line between two points.

    lvl = ecg_reference_level(ecg, fs, start, end=None, kind="point", offset_ms=0.0)

E.g. the ST level at J + 80 ms against the PR segment:
    st80 = ecg_wave_amplitude(ecg, fs, j, kind="value", offset_ms=80.0,
                              ref=ecg_reference_level(ecg, fs, p_off, qrs_on, kind="mean"))

kind "point" gives the value at start + offset_ms (e.g. the level at QRS onset); "mean" the time-weighted mean
over [start, end] (exact for the piecewise-linear signal, e.g. the PR or TP segment); "median" the median of the
samples at the two ends and at every whole sample index between them; "line" the line through the signal at
start and end, returned as (v0, t0, slope) and accepted as ref= by ecg_wave_amplitude, ecg_wave_area,
ecg_qrs_wave_labels and ecg_wave_peaks.

Points are 0-based sample indexes, fractional where needed (the signal is a straight line between samples); the
level is in the unit of the signal. Which level a measurement uses is the caller's choice; nothing here picks one.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/levels.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/levels.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._piecewise import MS_PER_S, as_signal, breakpoints, inside, missing, sample, window

KINDS = ("point", "mean", "median", "line")


def ecg_reference_level(ecg, fs, start, end=None, kind="point", offset_ms=0.0):
    """Reference level of one ECG lead: the baseline an amplitude, area or wave split is measured against.

    The lead is read as a straight line between samples, so every level is exact for that
    piecewise-linear signal: "point" interpolates the signal at ``start + offset_ms``; "mean"
    integrates it over [start, end] with the trapezoid rule on its knots (the two ends and every
    whole sample between them) and divides by the length; "median" takes the median of the
    signal at those knots (robust to a spike in the segment); "line" returns the straight line
    through the signal at ``start`` and ``end`` (a baseline that follows a drift, e.g. between
    the PR and the TP segments). Typical segments are the PR segment (P offset to QRS onset)
    and the TP segment.

    Parameters
    ----------
    ecg : array_like
        One lead (a vector), e.g. an average beat; read as a straight line between samples.
    fs : float
        Sampling frequency (Hz).
    start : float
        Sample index (0-based, may be fractional; NaN = missing) of the point ("point") or of the segment start.
    end : float, optional
        Sample index of the segment end ("mean", "median", "line").
    kind : {"point", "mean", "median", "line"}
        The level (see the module help).
    offset_ms : float
        ms added to `start` for kind "point" (default 0).

    Returns
    -------
    level : float or ndarray
        The level in the unit of `ecg`; for kind "line" the array (v0, t0, slope) of the line
        v0 + slope (t - t0), t in samples. NaN (or an array of NaN) when a point is missing, lies outside the
        signal, the segment is reversed, or the two points of the line coincide.

    Examples
    --------
    ST level at J + 80 ms against the mean of the PR segment (0-based fiducials at 500 Hz):

    >>> pr = ecg_reference_level(ecg, 500, p_off, qrs_on, kind="mean")  # doctest: +SKIP
    >>> st80 = ecg_wave_amplitude(ecg, 500, j, kind="value", offset_ms=80.0, ref=pr)  # doctest: +SKIP

    See Also
    --------
    oset.ecg.features.st_level_model : a model of the ST level of an average beat.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/levels.py (at_point, mean_over, median_over,
    line_between, level_value).
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    x = as_signal(ecg)
    nan_line = np.full(3, np.nan)
    # Point: the signal at start + offset_ms (offset converted to samples).
    if kind == "point":
        if missing(start):
            return float("nan")
        t = float(start) + offset_ms * fs / MS_PER_S
        return sample(x, t) if inside(x, t) else float("nan")
    # Line through the signal at start and end, extended beyond them; it may slope either way (end before start
    # is allowed), but two coinciding points define no line.
    if kind == "line":
        if missing(start) or missing(end):
            return nan_line
        t0, t1 = float(start), float(end)
        if not (inside(x, t0) and inside(x, t1)) or t1 == t0:
            return nan_line
        v0, v1 = sample(x, t0), sample(x, t1)
        return np.array([v0, t0, (v1 - v0) / (t1 - t0)])
    # Mean and median need a segment on the signal in time order; a zero-length segment is its one point.
    w = window(x, start, end)
    if not isinstance(w, tuple):
        return float("nan")
    t0, t1 = w
    if t1 == t0:
        return sample(x, t0)
    pts = breakpoints(t0, t1)
    # Mean: the trapezoid area over the knots divided by the length, exact for the piecewise-linear signal.
    if kind == "mean":
        vals = [sample(x, t) for t in pts]
        area = sum((vals[i] + vals[i + 1]) / 2.0 * (pts[i + 1] - pts[i]) for i in range(len(pts) - 1))
        return area / (t1 - t0)
    # Median of the knot values: the middle one, or the mean of the two middle ones for an even count.
    vals = sorted(sample(x, t) for t in pts)
    n = len(vals)
    return vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2.0
