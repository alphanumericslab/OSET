"""
ecg_wave_point - New ECG points (sample indexes) made from given points: a point shifted by ms or by a fraction of
the RR interval (e.g. J + 80 ms, J + RR/16), the point at a fraction of a segment (e.g. the ST midpoint), and the
sample index of the extreme of one lead in a window.

    k = ecg_wave_point(fs, start, kind="shift", ms=80.0)
    k = ecg_wave_point(fs, start, end, kind="fraction", fraction=0.5)
    k = ecg_wave_point(fs, start, end, kind="extreme_index", ecg=x, ref=None, extreme="abs")

Points are 0-based sample indexes, fractional where needed; NaN = not measured, which gives NaN. For kinds
"shift" and "fraction" the inputs may be arrays; the output has their broadcast shape.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/timing.py and amplitude.py)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/timing.py and
    amplitude.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._piecewise import MS_PER_S, as_signal, level, window
from .ecg_wave_amplitude import EXTREMES, _extreme

KINDS = ("shift", "fraction", "extreme_index")


def _out(v):
    """A float for a scalar result, else the array (the broadcast shape of the inputs)."""
    v = np.asarray(v, dtype=float)
    return float(v) if v.ndim == 0 else v


def ecg_wave_point(fs, start, end=None, kind="shift", ms=0.0, rr_fraction=None, rr_ms=None, fraction=0.5, ecg=None,
                   ref=None, extreme="abs"):
    """A point (sample index) made from other points.

    Builds the measurement points that ECG criteria define relative to the delineated fiducials:

    - kind "shift": a point shifted by a time in ms and/or by a fraction of the RR interval, e.g. J + 80 ms (ST
      measurement point) or J + RR/16; the shifts are converted from ms to samples (x fs / 1000).
    - kind "fraction": the point at a given fraction of a segment, by linear interpolation between its ends, e.g.
      the ST-segment midpoint.
    - kind "extreme_index": the sample index of the extreme of one lead in a window, against a reference level
      (zero, a constant or a baseline line), the same knot as ecg_wave_amplitude(kind="extreme") reports. The lead
      is read as a straight line between samples, so the candidates are the window ends (interpolated) and the
      whole samples between them.

    Points are 0-based sample indexes, fractional where needed; NaN (not measured) gives NaN.

    Parameters
    ----------
    fs : float
        Sampling frequency (Hz).
    start : float or array_like
        Sample index of the point (kind "shift") or of the segment or window start.
    end : float or array_like, optional
        Sample index of the segment or window end (kinds "fraction" and "extreme_index").
    kind : {"shift", "fraction", "extreme_index"}
        "shift": start + ms + rr_fraction x rr_ms; "fraction": start + fraction (end - start) (0.5 is the
        midpoint); "extreme_index": the sample index of the extreme of `ecg` against `ref` in [start, end] (the
        first one if several are equal).
    ms : float
        Shift in ms (kind "shift").
    rr_fraction : float, optional
        Shift as a fraction of `rr_ms` (kind "shift"); needs `rr_ms`.
    rr_ms : float or array_like, optional
        RR interval (ms) for `rr_fraction`.
    fraction : float
        Position in the segment (kind "fraction").
    ecg : array_like, optional
        One lead (kind "extreme_index").
    ref : None, float or array_like, optional
        Reference level (kind "extreme_index"): None (zero), a constant, or the line (v0, t0, slope) of
        ecg_reference_level(kind="line").
    extreme : {"abs", "max", "min"}
        Kind "extreme_index": the value farthest from the level, the highest or the lowest.

    Returns
    -------
    k : float or ndarray
        Sample index; NaN where a point is NaN, or (kind "extreme_index") the level is NaN, the window lies
        outside the signal or is reversed.

    See Also
    --------
    oset.ecg.features.ecg_wave_timing : durations in ms.
    oset.ecg.features.ecg_wave_amplitude : the value of the extreme (kind "extreme").

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/timing.py (shift, fraction_point) and amplitude.py
    (extreme_index).

    Examples
    --------
    ST measurement point J + 80 ms and the ST midpoint, at 500 Hz:

    >>> k_st = ecg_wave_point(500, j_point, kind="shift", ms=80.0)  # doctest: +SKIP
    >>> k_mid = ecg_wave_point(500, j_point, t_onset, kind="fraction", fraction=0.5)  # doctest: +SKIP
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    # Shift: the point plus ms and plus a fraction of the RR interval, both converted from ms to samples.
    if kind == "shift":
        t = np.asarray(start, dtype=float) + ms * fs / MS_PER_S
        if rr_fraction is not None:
            if rr_ms is None:
                raise ValueError("rr_fraction needs rr_ms (the RR interval in ms)")
            t = t + rr_fraction * np.asarray(rr_ms, dtype=float) * fs / MS_PER_S
        return _out(t)
    if end is None:
        raise ValueError(f"kind {kind!r} needs end")
    # Fraction: linear position in the segment (0 the start, 1 the end).
    if kind == "fraction":
        t0 = np.asarray(start, dtype=float)
        return _out(t0 + fraction * (np.asarray(end, dtype=float) - t0))
    # Extreme index: the arguments the window search needs.
    if ecg is None:
        raise ValueError("kind 'extreme_index' needs ecg")
    if extreme not in EXTREMES:
        raise ValueError("extreme must be 'max', 'min' or 'abs'")
    # The knot of the extreme that ecg_wave_amplitude(kind="extreme") returns; a missing level or an unusable
    # window (outside the signal or reversed) is not measured.
    x = as_signal(ecg)
    lvl = level(ref)
    w = window(x, start, end)
    if lvl is None or not isinstance(w, tuple):
        return float("nan")
    return _extreme(x, w[0], w[1], lvl, extreme)[1]
