"""
ecg_wave_timing - Timing of ECG points in ms: the duration between two points (an interval, a wave duration, a
time to peak), or the time of a point from an origin.

    ms = ecg_wave_timing(fs, start, end, kind="duration")
    ms = ecg_wave_timing(fs, start, kind="time_of", origin=0.0)

Timing needs no signal, only fs and points as sample indexes (0-based, may be fractional; NaN = not measured,
which gives NaN). Inputs may be numbers or arrays (one value per beat or per lead); the output has their
broadcast shape. Points made from points (in samples) are ecg_wave_point.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/timing.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/timing.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

MS_PER_S = 1000.0  # ms per s
KINDS = ("duration", "time_of")


def _out(v):
    """A float for a scalar result, else the array."""
    v = np.asarray(v, dtype=float)
    return float(v) if v.ndim == 0 else v


def ecg_wave_timing(fs, start, end=None, kind="duration", origin=0.0):
    """Durations and times of ECG points, in ms.

    Both kinds are a difference of sample indexes converted to ms, ``(b - a) * 1000 / fs``:
    "duration" is ``end - start`` (e.g. the PR, QRS or QT interval from its onset and offset,
    or a time to peak), "time_of" is ``start - origin`` (e.g. the time of the R peak from the
    beat start). The inputs broadcast, so per-beat or per-lead arrays give per-beat or
    per-lead results; a NaN point gives NaN.

    Parameters
    ----------
    fs : float
        Sampling frequency (Hz).
    start : float or array_like
        Sample index of the first point (kind "duration") or of the point (kind "time_of").
    end : float or array_like, optional
        Sample index of the second point (kind "duration").
    kind : {"duration", "time_of"}
        "duration": (end - start) in ms (negative when end is earlier); "time_of": the time of `start` in ms from
        `origin`.
    origin : float or array_like
        Sample index of the time origin (kind "time_of", default 0: the start of the signal).

    Returns
    -------
    t : float or ndarray
        ms, in the broadcast shape of the inputs; NaN where a point is NaN.

    Examples
    --------
    QRS duration (ms) of three beats at 500 Hz from 0-based QRS onsets and offsets:

    >>> ecg_wave_timing(500, [100, 600, 1100], [145, 646, 1144])
    array([90., 92., 88.])

    See Also
    --------
    oset.ecg.features.ecg_wave_point : points made from points (sample indexes).
    oset.ecg.features.ecg_time_intervals_features : the interval features of a record.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/timing.py (duration, interval, time_to_peak, time_of).
    """
    if kind not in KINDS:
        raise ValueError("kind must be 'duration' or 'time_of'")
    t0 = np.asarray(start, dtype=float)
    if kind == "duration":
        if end is None:
            raise ValueError("kind 'duration' needs end")
        return _out((np.asarray(end, dtype=float) - t0) * MS_PER_S / fs)
    # Time of a point: its duration from the origin.
    return _out((t0 - np.asarray(origin, dtype=float)) * MS_PER_S / fs)
