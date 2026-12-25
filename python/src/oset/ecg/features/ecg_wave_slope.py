"""
ecg_wave_slope - Slope of the straight line between the signal at two points of one ECG lead, in amplitude unit
per ms, or its angle in degrees as drawn on paper (paper speed and gain given).

    s = ecg_wave_slope(ecg, fs, start, end, kind="slope")
    deg = ecg_wave_slope(ecg, fs, start, end, kind="angle", mm_per_mv=None, mm_per_s=None, amplitude_per_mv=1.0)

kind "angle" needs the paper scale, mm_per_mv and mm_per_s (standard paper: 10 and 25); amplitude_per_mv is 1 for a
signal in mV and 1000 for uV.

The angle is atan((rise in mV x mm_per_mv) / (run in s x mm_per_s)), between -90 and +90 degrees. With ecg=None
and kind="angle", the rise (amplitude unit) and run (ms) are given directly as `start` and `end`.

Points are 0-based sample indexes, fractional where needed (the signal is a straight line between samples).

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/area.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/area.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

from ._piecewise import MS_PER_S, as_signal, inside, missing, sample

KINDS = ("slope", "angle")
NAN = float("nan")


def _paper_angle(rise, run_ms, mm_per_mv, mm_per_s, amplitude_per_mv):
    """Angle (deg, -90 to +90) on paper of a line rising `rise` (amplitude unit) over `run_ms` ms; NaN for a
    missing input or a zero run."""
    if missing(rise) or missing(run_ms) or run_ms == 0:
        return NAN
    # Rise and run in mm on paper: amplitude to mV to mm, ms to s to mm.
    y_mm = rise / amplitude_per_mv * mm_per_mv
    x_mm = run_ms / MS_PER_S * mm_per_s
    # A negative run (end before start) uses atan, which keeps the angle in -90 to +90 as for a positive run.
    return math.degrees(math.atan2(y_mm, x_mm)) if x_mm > 0 else math.degrees(math.atan(y_mm / x_mm))


def ecg_wave_slope(ecg, fs, start, end, kind="slope", mm_per_mv=None, mm_per_s=None, amplitude_per_mv=1.0):
    """Slope, or angle on paper, of the line between two points of one ECG lead.

    The signal is read as a straight line between samples, so the two points may be fractional sample indexes
    (the values are interpolated). The slope is the rise of the raw signal (no reference level) over the time
    between the points, e.g. the ST-segment slope from J to J + 80 ms. The angle is that of the same line as
    drawn on paper at the given gain and speed: atan((rise in mV x mm_per_mv) / (run in s x mm_per_s)).

    Parameters
    ----------
    ecg : array_like or None
        One lead (a vector), in any amplitude unit (the unit of the slope; for kind "angle" set
        `amplitude_per_mv` to match). None with kind "angle": `start` is the rise (unit of `ecg`) and `end` the
        run (ms).
    fs : float
        Sampling frequency (Hz).
    start, end : float
        Sample indexes (0-based, may be fractional; NaN = missing) of the two points.
    kind : {"slope", "angle"}
        Amplitude unit per ms, or degrees on paper.
    mm_per_mv, mm_per_s : float
        Paper gain (mm/mV) and speed (mm/s) for kind "angle" (standard paper: 10 and 25); required for kind
        "angle".
    amplitude_per_mv : float
        The size of 1 mV in the amplitude unit of `ecg` (unit of `ecg` per mV), used by kind "angle" only to
        convert the rise to mV before the paper gain (rise in mV = rise / amplitude_per_mv): 1 for `ecg` in mV,
        1000 for `ecg` in uV, 1e-3 for `ecg` in V. The paper gain `mm_per_mv` is defined per mV, so the angle
        needs this conversion; kind "slope" ignores it (its output is in the unit of `ecg` per ms). Default 1
        (`ecg` in mV); with `ecg` in uV, pass ``amplitude_per_mv=1000``.

    Returns
    -------
    s : float
        The slope (amplitude unit / ms) or the angle (degrees); NaN when a point is missing or outside the
        signal, or the two points coincide.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/area.py (slope, slope_angle, angle_on_paper).
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    if kind == "angle" and (mm_per_mv is None or mm_per_s is None):
        raise ValueError("kind 'angle' needs mm_per_mv (paper gain, mm/mV) and mm_per_s (paper speed, mm/s)")
    # Without a signal the rise and the run are given directly.
    if ecg is None:
        if kind != "angle":
            raise ValueError("ecg=None is only for kind 'angle' (rise and run given)")
        return _paper_angle(start, end, mm_per_mv, mm_per_s, amplitude_per_mv)
    x = as_signal(ecg)
    if missing(start) or missing(end):
        return NAN
    t0, t1 = float(start), float(end)
    # Coinciding points give no slope; for the angle the zero run is caught in _paper_angle.
    if kind == "slope" and t1 == t0:
        return NAN
    if not (inside(x, t0) and inside(x, t1)):
        return NAN
    # The rise of the raw signal between the two points (no reference level).
    rise = sample(x, t1) - sample(x, t0)
    if kind == "slope":
        return rise / ((t1 - t0) * MS_PER_S / fs)
    return _paper_angle(rise, (t1 - t0) * MS_PER_S / fs, mm_per_mv, mm_per_s, amplitude_per_mv)
