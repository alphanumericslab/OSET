"""
terminal_qrs_notch_slur - End-QRS notch (J wave) or slur on the downslope of the terminal R wave, with its Jo
(start) and Jp (peak of the notch, or onset of the slur) amplitudes, after the early-repolarization consensus.

    res = terminal_qrs_notch_slur(x, fs, qrs_onset, qrs_offset, params)

The terminal positive wave of the QRS (the last R or R') is followed from its peak to QRS offset +
`search_after_ms` (the J wave may lie at or just beyond an automatic QRS offset):
- notch: a positive deflection inscribed on the downslope: a local minimum (Jo) followed by a local maximum (Jp)
  with Jp - Jo >= `notch_min_uV`, the whole notch above the QRS-onset level;
- slur: an abrupt change of the downslope above the level: a knee where the slope magnitude falls below
  `knee_ratio` of the steepest downslope within `knee_ms` of a stretch at least `abrupt_frac` as steep, followed by
  a slowly falling stretch (faster than `st_slope_uV_per_ms`) of at least `slur_min_ms` and `slur_min_fall_uV` that
  flattens into the ST segment while still above the level and keeps its slope (half-way along it the fall is still
  `shoulder_frac` as fast as at the knee: a shoulder, not the steady deceleration of a normal downslope). The slur
  lies entirely above the baseline: a downslope that returns to the level is not a slur, and a normal J point is a
  knee followed directly by the ST segment. Jp = Jo = the onset of the slur (the knee).
Only the lower part of the downslope is searched (levels at most `max_level_frac` of the R peak): a notch high on
the R wave is a QRS notch, not an end-QRS notch.

Macfarlane et al. (2015, cited by the J-wave syndromes consensus report, Antzelevitch et al. 2016, p. 2) define Jp
as 'the peak of an end QRS notch and/or the onset of an end QRS slur' and Jo as its start; the limits above are not
printed there and are choices of this implementation (parameters).

The notch is looked for first; a lead with a notch is not tested for a slur.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A beat that contains NaN raises ValueError("beat contains NaN"); a fixed key set: a missing number is NaN
          (was None), a missing point or label None

Authors:
    Reza Sameni, 2026

References:
    P. W. Macfarlane et al., The early repolarization pattern: a consensus paper, J Am Coll Cardiol
    2015;66:470-477, doi:10.1016/j.jacc.2015.05.033.
    C. Antzelevitch et al., J-Wave syndromes expert consensus conference report: emerging concepts and gaps in
    knowledge, J Arrhythm 2016;32:315-339,
    doi:10.1016/j.joa.2016.07.002.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.morphology._morphology_common import (
    as_index,
    beat_array,
    local_extrema,
    n_of,
    smooth,
    split_signed,
)

DEFAULTS = {
    "search_after_ms": 20.0,    # ms; beyond QRS offset (chosen)
    "notch_min_uV": 20.0,       # µV; Jp - Jo of a notch (chosen)
    "knee_ratio": 0.35,         # slur onset: slope magnitude below this fraction of the steepest (chosen)
    "knee_ms": 8.0,             # ms; ... within this time after a steep stretch (abrupt; chosen)
    "abrupt_frac": 0.6,         # 'steep' = at least this fraction of the steepest downslope (chosen)
    "shoulder_frac": 0.6,       # slope half-way along the slur / slope at the knee (chosen)
    "st_slope_uV_per_ms": 2.0,  # µV/ms; the slur ends where the fall is slower than this (chosen)
    "slur_min_ms": 8.0,         # ms; shortest slur (chosen)
    "slur_min_fall_uV": 30.0,   # µV; smallest fall along the slur (chosen)
    "max_level_frac": 0.5,      # search the lower half of the R downslope (chosen)
    "min_r_uV": 100.0,          # µV; a terminal R smaller than this is not 'prominent' (chosen)
    "wave_min_uV": 20.0,        # µV; smallest deflection that counts as a wave in the QRS split
    "smooth_ms": 4.0,           # ms; moving average before the search
    "slur_min_samples": 3,      # count: the downslope needs this many samples for the slur test
}


def terminal_qrs_notch_slur(x, fs, qrs_onset, qrs_offset, params=None):
    """Find an end-QRS notch (J wave) or slur on the terminal R downslope of one lead, with its Jo and Jp points.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    qrs_onset, qrs_offset : float
        Sample indices (0-based) of QRS onset and offset.
    params : dict, optional
        Overrides of `DEFAULTS`.

    Returns
    -------
    dict
        kind : 'notch', 'slur' or 'none' (None when the lead has no terminal R wave to examine);
        jo, jp : sample indices (0-based, or None); jo_uV, jp_uV : levels against QRS onset (µV; 0.0 for 'none',
        NaN when kind is None). The key set is fixed.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window).
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    on, off = as_index(qrs_onset, n), as_index(qrs_offset, n)
    out = {"kind": None, "jo": None, "jp": None, "jo_uV": float("nan"), "jp_uV": float("nan")}
    if on is None or off is None or off <= on:
        return out
    # Levels against the raw sample at QRS onset; the terminal R is the last positive wave of the QRS.
    base = float(x[on])
    y = smooth(x, fs, p["smooth_ms"]) - base
    waves = [w for w in split_signed(y[on:off + 1], on, p["wave_min_uV"]) if w["sign"] > 0]
    # No positive wave: nothing to examine (kind None); a small terminal R: examined and found without notch or slur.
    if not waves or waves[-1]["amp"] < p["min_r_uV"]:
        out["kind"] = "none" if waves else None
        if waves:
            out["jo_uV"] = out["jp_uV"] = 0.0
        return out
    w = waves[-1]
    pk, r_amp = w["peak"], w["amp"]
    # Search from the R peak to QRS offset + search_after_ms; only levels up to max_level_frac of the R peak count.
    end = min(off + n_of(p["search_after_ms"], fs), n - 1)  # not past the beat's last sample
    seg = y[pk:end + 1]
    cap = p["max_level_frac"] * r_amp
    # Notch: the first local minimum (Jo) above the level followed by a local maximum (Jp) in the lower part of the
    # downslope, at least notch_min_uV higher.
    maxima, minima = local_extrema(seg)
    for m in minima:
        later = maxima[maxima > m]
        if later.size == 0:
            continue
        q = later[0]
        if seg[m] > 0 and seg[q] <= cap and seg[q] - seg[m] >= p["notch_min_uV"]:
            out.update(kind="notch", jo=pk + int(m), jp=pk + int(q), jo_uV=float(seg[m]), jp_uV=float(seg[q]))
            return out
    # Slur: a knee of the downslope above the level (the slope magnitude falls below knee_ratio x the
    # steepest downslope) followed by a slowly falling stretch (slope magnitude above st_slope_uV_per_ms) that
    # lasts >= slur_min_ms and falls >= slur_min_fall_uV before the trace flattens into the ST segment (Jt).
    # The slope is taken on the smoothed trace, in µV per ms so that the limits do not depend on fs.
    d = -np.gradient(y)[pk:end + 1] * fs / 1000.0          # µV per ms, positive while falling
    if d.size >= p["slur_min_samples"]:
        k_steep = int(np.argmax(d))
        steep = d[k_steep]
        # Knee: the first sample after the steepest point where the fall slows below knee_ratio x steepest; the
        # search stops once the trace is within notch_min_uV of the level (no slur near the baseline, where the
        # normal J point and ST segment lie).
        knee = None
        for k in range(k_steep + 1, len(d)):
            if seg[k] <= p["notch_min_uV"]:
                break
            if d[k] < p["knee_ratio"] * steep:
                knee = k
                break
        if knee is not None:
            # abrupt: the downslope was still steep (>= abrupt_frac x steepest) within knee_ms before the knee
            k0 = max(knee - n_of(p["knee_ms"], fs), 0)
            if d[k0:knee].max(initial=0.0) < p["abrupt_frac"] * steep:  # 0 for an empty window
                knee = None
        if knee is not None and seg[knee] <= cap:
            # Jt: follow the falling stretch until the fall is slower than the ST slope or the level is reached.
            jt = knee
            while jt < len(d) - 1 and d[jt] > p["st_slope_uV_per_ms"] and seg[jt] > 0:
                jt += 1
            dur = 1000.0 * (jt - knee) / fs
            fall = seg[knee] - seg[jt]
            ends_above = d[jt] <= p["st_slope_uV_per_ms"] and seg[jt] > 0     # Jt above the level
            # a shoulder, not a decay: half-way along the stretch the fall is still >= shoulder_frac as fast as
            # at the knee (a normal downslope decelerates steadily into the ST segment)
            shoulder = d[(knee + jt) // 2] >= p["shoulder_frac"] * d[knee]
            # A slur: it flattens above the level, keeps its slope, and is long and deep enough.
            if ends_above and shoulder and dur >= p["slur_min_ms"] and fall >= p["slur_min_fall_uV"]:
                out.update(kind="slur", jo=pk + int(knee), jp=pk + int(knee), jo_uV=float(seg[knee]),
                           jp_uV=float(seg[knee]))  # slur: Jo = Jp = the knee
                return out
    # A terminal R without notch or slur: kind 'none', Jo and Jp levels 0.
    out.update(kind="none", jo_uV=0.0, jp_uV=0.0)
    return out
