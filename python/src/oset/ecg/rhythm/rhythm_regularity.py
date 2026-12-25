"""
rhythm_regularity - Rate and regularity of the atrial and ventricular rhythms of an ECG record: rates, mean,
sample SD, coefficient of variation and range of the PP and RR intervals, and the atrial events per RR interval.

    out = rhythm_regularity(r_peaks, atrial_peaks, fs)

No threshold is applied: whether a rhythm is regular is the caller's decision. The range (longest minus shortest
interval, ms) and the range in percent of the mean interval are the measures of a 'constant' or 'regular' rate that
a diagnostic criterion reads against its own tolerance; both are NaN with fewer than two intervals (one interval
shows no variation). Both rates are 60000 / the mean interval of the intervals given (no minimum number of
intervals: that is a policy of the caller).

The atrial events are the P peaks, or the f / F wave peaks in fibrillation or flutter. Event times are sample
indexes (0-based) at the sampling frequency fs (Hz); intervals are in ms, rates in beats per minute. An input that
is None (not available) makes every quantity that needs it NaN.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/rhythm.py, R71, R83); help text and
        comments revised

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/rhythm.py
    (rate_and_regularity).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

from ._rhythm_common import NAN, check_fs, intervals, p_per_rr, rate, vec

PCT = 100.0  # percent per unit


def _summary(vals):
    """mean, sample SD, CV, range, range in percent of the mean (NaN where not defined)."""
    n = len(vals)
    # SD with n - 1 (sample SD); the SD, the range and its percentage need two intervals.
    mean = sum(vals) / n if n > 0 else NAN
    sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (n - 1)) if n >= 2 else NAN
    cv = NAN if math.isnan(sd) or math.isnan(mean) or mean == 0 else sd / mean
    rng = max(vals) - min(vals) if n >= 2 else NAN
    rng_pct = NAN if n < 2 or mean == 0 else (max(vals) - min(vals)) / mean * PCT
    return mean, sd, cv, rng, rng_pct


def _mode(vals):
    """Most frequent value of a non-empty list; the smallest one on ties (a deterministic rule, independent of the
    order of the list)."""
    counts = {}
    for v in vals:
        counts[v] = counts.get(v, 0) + 1
    top = max(counts.values())
    return min(v for v, c in counts.items() if c == top)


def rhythm_regularity(r_peaks, atrial_peaks, fs):
    """Rate-and-regularity summary of a record.

    Parameters
    ----------
    r_peaks : array_like or None
        0-based sample indexes of the R peaks, increasing (None: not available).
    atrial_peaks : array_like or None
        0-based sample indexes of the atrial events (P peaks, or f / F wave peaks), increasing; None: not
        available.
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    out : dict
        Fixed keys: "atrial_rate", "ventricular_rate" (bpm); "pp", "rr" (the intervals, ms); "pp_mean",
        "rr_mean", "pp_sd", "rr_sd" (ms, n - 1); "pp_cv", "rr_cv"; "pp_range", "rr_range" (ms);
        "pp_range_pct", "rr_range_pct" (percent of the mean); "atrial_per_rr" (atrial events after the previous
        R peak and up to this one, per RR interval), "atrial_per_rr_mean", "atrial_per_rr_mode" (the smaller on
        ties); "atrial_count", "ventricular_count". NaN for a number that is not defined (an input that is None,
        fewer than two intervals for an SD or a range).

    Examples
    --------
    Second-degree AV block with 2:1 conduction (fs = 500 Hz): P waves every 400 ms, QRS every 800 ms:

    >>> p = np.arange(10) * 200 + 50
    >>> r = np.arange(5) * 400 + 130
    >>> out = rhythm_regularity(r, p, 500.0)
    >>> out["atrial_rate"], out["ventricular_rate"], out["atrial_per_rr_mode"]
    (150.0, 75.0, 2.0)

    See Also
    --------
    oset.ecg.rhythm.rr_interval_series, oset.ecg.rhythm.hr_from_peaks

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/rhythm.py (rate_and_regularity).
    """
    fs = check_fs(fs)
    out = {}
    # PP and RR intervals and their summaries; all NaN for an input that is None.
    for tag, peaks in (("pp", atrial_peaks), ("rr", r_peaks)):
        vals = [] if peaks is None else [v for _, v in intervals(fs, vec(peaks))]
        mean, sd, cv, rng, rng_pct = _summary(vals) if peaks is not None else (NAN,) * 5
        out.update({tag: np.array(vals, dtype=float), f"{tag}_mean": mean, f"{tag}_sd": sd, f"{tag}_cv": cv,
                    f"{tag}_range": rng, f"{tag}_range_pct": rng_pct})
    # Rates from the mean intervals.
    out["atrial_rate"] = rate(out["pp_mean"])
    out["ventricular_rate"] = rate(out["rr_mean"])
    # Atrial events per RR interval: those after the previous R peak and up to this one (needs both inputs).
    per = [] if atrial_peaks is None or r_peaks is None else [c for _, c in p_per_rr(vec(atrial_peaks), vec(r_peaks))]
    out["atrial_per_rr"] = np.array(per, dtype=float)
    out["atrial_per_rr_mean"] = sum(per) / len(per) if len(per) > 0 else NAN
    out["atrial_per_rr_mode"] = float(_mode(per)) if len(per) > 0 else NAN
    out["atrial_count"] = NAN if atrial_peaks is None else float(len(vec(atrial_peaks)))
    out["ventricular_count"] = NAN if r_peaks is None else float(len(vec(r_peaks)))
    return out
