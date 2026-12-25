"""
ecg_wave_amplitude - Amplitudes of one ECG lead against a reference level: the value at a point (with an offset
in ms or a fraction of the RR interval), at a fraction of a segment, the difference between two points, the
extreme in a window, the peak-to-peak value, the mean over a window and the deviation from
the chord of a segment.

    a = ecg_wave_amplitude(ecg, fs, start, end=None, kind="value", ref=None, offset_ms=0.0,
                           rr_fraction=None, rr_ms=None, fraction=0.5, extreme="abs")

The signal is a straight line between samples, so a point may be a fractional sample index. The function never
searches for a point: a window's bounds are always given (e.g. by a delineation).

Points are 0-based sample indexes; amplitudes are in the unit of `ecg`. On the piecewise-linear signal the extreme
of a window lies on one of its knots (the two ends and the whole samples between them), so only the knots are read.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/amplitude.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/amplitude.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from ._piecewise import (
    MS_PER_S,
    as_signal,
    breakpoints,
    inside,
    level,
    level_at,
    missing,
    sample,
    window,
)
from .ecg_reference_level import ecg_reference_level
from .ecg_wave_area import ecg_wave_area

KINDS = ("value", "fraction", "difference", "extreme", "peak_to_peak", "mean", "chord_deviation")
EXTREMES = ("max", "min", "abs")
NAN = float("nan")


def _value_at(x, fs, at, lvl, offset_ms=0.0, rr_fraction=None, rr_ms=None):
    """Signal minus level at the sample index at + offset_ms + rr_fraction x rr_ms; NaN when an input is missing
    or the point lies outside the signal."""
    if lvl is None or missing(at) or (rr_fraction is not None and missing(rr_ms)):
        return NAN
    # The shifts are in ms; convert them to samples.
    t = float(at) + offset_ms * fs / MS_PER_S
    if rr_fraction is not None:
        t += rr_fraction * float(rr_ms) * fs / MS_PER_S
    if not inside(x, t):
        return NAN
    return sample(x, t) - level_at(lvl, t)


def _extreme(x, t0, t1, lvl, how):
    """(value against the level, sample index) of the extreme on the knots of [t0, t1]; the first one on a tie (time
    order, so that the result does not depend on the platform)."""
    best_v = best_t = best_key = None
    for t in breakpoints(t0, t1):
        v = sample(x, t) - level_at(lvl, t)
        # One ranking key for the three extremes: highest, lowest (negated), farthest from the level.
        key = v if how == "max" else -v if how == "min" else abs(v)
        if best_v is None or key > best_key:  # strict: a later equal value does not replace the first
            best_v, best_t, best_key = v, t, key
    return best_v, best_t


def ecg_wave_amplitude(ecg, fs, start, end=None, kind="value", ref=None, offset_ms=0.0, rr_fraction=None,
                       rr_ms=None, fraction=0.5, extreme="abs"):
    """Amplitude of one ECG lead at a point or over a window, against a reference level.

    The lead is read as a straight line between samples, so points may be fractional sample
    indexes (e.g. delineated fiducial points) and are evaluated by linear interpolation. The
    reference level (zero, a constant or a line such as the baseline through two isoelectric
    points) is subtracted at the same time instant. Window measures read only the knots of the
    window (its two ends and the whole samples between them), where the extremes of a
    piecewise-linear signal lie; the mean is the exact time-weighted mean (signed area over
    the window length). The function never searches for a point: points and window bounds
    are inputs, e.g. from a delineation.

    Parameters
    ----------
    ecg : array_like
        One lead (a vector), e.g. an average beat.
    fs : float
        Sampling frequency (Hz).
    start : float
        Sample index (0-based, may be fractional; NaN = missing) of the point, or the window start.
    end : float, optional
        Sample index of the window end (all kinds but "value").
    kind : str
        "value"          the signal at start + offset_ms + rr_fraction x rr_ms, minus the level there
                         (e.g. J + 80 ms, or J + RR/16 with rr_fraction=1/16);
        "fraction"       the signal at start + fraction (end - start), minus the level (0.5: midpoint);
        "difference"     the signal at end minus the signal at start (no reference level);
        "extreme"        the extreme against the level in [start, end] (see `extreme`);
        "peak_to_peak"   highest minus lowest value in [start, end] (no reference level);
        "mean"           time-weighted mean of the signal minus the level over [start, end];
        "chord_deviation" the signal at start + fraction (end - start) minus the chord from start to end
                         (positive when the signal bulges above it).
    ref : None, float or array_like, optional
        Reference level: None (the signal's zero), a constant, or the line (v0, t0, slope) of
        ecg_reference_level(kind="line"). NaN = missing.
    offset_ms : float
        ms added to the point (kind "value").
    rr_fraction : float, optional
        Fraction of `rr_ms` added to the point (kind "value"); needs `rr_ms`.
    rr_ms : float, optional
        RR interval (ms) for `rr_fraction`.
    fraction : float
        Position in the segment for kinds "fraction" and "chord_deviation" (default 0.5).
    extreme : {"abs", "max", "min"}
        For kind "extreme": the value farthest from the level (signed), the highest or the
        lowest.

    Returns
    -------
    a : float
        Amplitude in the unit of `ecg`; NaN when a point or the level is
        missing, a point lies outside the signal or the window is reversed.

    Raises
    ------
    ValueError
        Unknown `kind` or `extreme`, or `rr_fraction` given without `rr_ms`.

    Examples
    --------
    ST level 80 ms after the J point (QRS offset), against the baseline line through the
    QRS onset and the end of the T wave (0-based sample indexes from a delineation):

    >>> base = ecg_reference_level(beat, fs, qrs_on, t_end, kind="line")  # doctest: +SKIP
    >>> st80 = ecg_wave_amplitude(beat, fs, qrs_off, offset_ms=80.0, ref=base)  # doctest: +SKIP

    R-wave amplitude: the highest value in the QRS window against the same baseline:

    >>> r_amp = ecg_wave_amplitude(beat, fs, qrs_on, qrs_off, kind="extreme",
    ...                            ref=base, extreme="max")  # doctest: +SKIP

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/amplitude.py (value_at, value_at_fraction, difference,
    extreme, peak_to_peak, mean_value, chord_deviation).

    See Also
    --------
    oset.ecg.features.ecg_wave_point : the sample index of the extreme (kind "extreme_index").
    oset.ecg.features.ecg_fiducials_avg_amp : amplitudes at the fiducial points of the average beat.
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    if extreme not in EXTREMES:
        raise ValueError("extreme must be 'max', 'min' or 'abs'")
    if rr_fraction is not None and rr_ms is None:
        raise ValueError("rr_fraction needs rr_ms (the RR interval in ms)")
    x = as_signal(ecg)
    lvl = level(ref)
    if kind == "value":
        return _value_at(x, fs, start, lvl, offset_ms, rr_fraction, rr_ms)
    # A point at a fraction of the segment; for the chord deviation the level is the chord, the line through the
    # signal at start and end (positive where the signal bulges above it).
    if kind in ("fraction", "chord_deviation"):
        if missing(start) or missing(end):
            return NAN
        if kind == "chord_deviation":
            lvl = level(ecg_reference_level(x, fs, start, end, kind="line"))
        t0, t1 = float(start), float(end)
        return _value_at(x, fs, t0 + fraction * (t1 - t0), lvl)
    # Difference of the raw signal at the two points: no reference level.
    if kind == "difference":
        zero = level(None)
        return _value_at(x, fs, end, zero) - _value_at(x, fs, start, zero)
    # Mean: the signed area (unit x ms) over the window length (ms); a zero-length window is its one point.
    if kind == "mean":
        a = ecg_wave_area(x, fs, start, end, mode="signed", ref=ref)
        w = window(x, start, end)
        if lvl is None or not isinstance(w, tuple):
            return NAN
        t0, t1 = w
        if t1 == t0:
            return _value_at(x, fs, t0, lvl)
        return a / ((t1 - t0) * MS_PER_S / fs)
    # Window measures: extreme against the level, or peak to peak on the raw signal (no
    # reference level: highest minus lowest raw value).
    if kind == "peak_to_peak":
        lvl = level(None)
    w = window(x, start, end)
    if lvl is None or not isinstance(w, tuple):
        return NAN
    t0, t1 = w
    if kind == "peak_to_peak":
        return _extreme(x, t0, t1, lvl, "max")[0] - _extreme(x, t0, t1, lvl, "min")[0]
    return _extreme(x, t0, t1, lvl, extreme)[0]
