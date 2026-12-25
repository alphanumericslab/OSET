"""
ecg_rate - Rate (beats or events per minute) from intervals in ms, or from a list of event times by count.

    bpm = ecg_rate(interval_ms, kind="interval")
    bpm = ecg_rate(times, fs, kind="count")

kind "interval" gives 60000 / interval for every interval (the input's shape, NaN for a non-positive interval);
kind "count" gives (number of events - 1) x 60000 / (time from the first to the last event, ms), NaN with fewer than
two events or a zero span. The count rate is the mean rate over the span: n events bound n - 1 intervals.

Event times are sample indexes (0-based) at the sampling frequency fs (Hz); intervals are in ms; rates in beats per
minute.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/rhythm.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/rhythm.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._rhythm_common import MS_PER_MIN, MS_PER_S, NAN, check_fs, rate, vec

KINDS = ("interval", "count")


def ecg_rate(x, fs=None, kind="interval"):
    """Rate in beats (events) per minute.

    Parameters
    ----------
    x : float or array_like
        Kind "interval": interval(s) in ms; kind "count": event times (sample indexes).
    fs : float, optional
        Sampling frequency (Hz); required by kind "count" (a ValueError when None or not positive).
    kind : {"interval", "count"}
        60000 / interval, or the rate from the number of events over their span.

    Returns
    -------
    bpm : float or ndarray
        Kind "interval": the rate of every interval, in the shape of `x`; kind "count": one rate. NaN where it is
        not defined.

    See Also
    --------
    oset.ecg.rhythm.hr_from_peaks : the rate from the median or trimmed-mean RR of an impulse train.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/rhythm.py (rate, rate_from_count).
    """
    if kind not in KINDS:
        raise ValueError("kind must be 'interval' or 'count'")
    # Interval: 60000 / interval, element by element; a scalar input gives a float.
    if kind == "interval":
        v = np.asarray(x, dtype=float)
        if v.ndim == 0:
            return rate(float(v))
        return np.vectorize(rate, otypes=[float])(v)
    # Count: n - 1 intervals over the span from the first to the last event; no span with fewer than two events.
    fs = check_fs(fs)
    t = vec(x)
    if len(t) < 2:
        return NAN
    span_ms = (t[-1] - t[0]) * MS_PER_S / fs
    return NAN if span_ms == 0 else (len(t) - 1) * MS_PER_MIN / span_ms  # all events at one time: no rate
