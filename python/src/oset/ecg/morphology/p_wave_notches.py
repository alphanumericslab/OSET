"""
p_wave_notches - Notches of the P wave of one lead of an average beat: the P wave is split into its positive and
negative parts against the P-onset level and each part is searched for notches (two peaks with a dip between them,
oset.ecg.morphology.wave_notches); the interval between the two peaks of a notch is the notch interval
('widely notched P wave (40 ms or more)', Hancock et al. 2009, AHA/ACCF/HRS recommendations, part V, p. 998).

    res = p_wave_notches(x, fs, p_onset, p_offset, params)

Method. The beat is smoothed by a centered moving average (smooth_ms) and referred to the raw sample at P onset. The P
window is cut into one-signed parts (split_signed); parts whose peak stays below part_min_uV are dropped, so a small
dip across the level does not split a wave. Each part is passed to wave_notches with slurs off: a notch is a local
minimum between two local maxima of the rectified part, at least notch_min_depth_uV below the smaller maximum and
still on the part's side of the level. The notch interval is the time between the two maxima.

A notched P wave arises because the right and left atrial peaks separate (Hancock et al. 2009, p. 998, left atrial
abnormality); the interval between the two humps is reported so that the caller can apply the 40 ms limit,
typically in lead II. The part and depth limits below are not printed in the literature; they are choices of this
implementation and parameters.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A beat with a NaN sample raises ValueError("beat contains NaN"); fixed key set (NaN for a missing number)
    2026 (v5.1.0): The error of a missing or too short window is a WaveWindowError (a ValueError; same message),
        which the 12-lead detectors read as "lead not measured". Levels on a threshold: see _morphology_common

Authors:
    Reza Sameni, 2026

References:
    E. W. Hancock et al., AHA/ACCF/HRS Recommendations for the standardization and interpretation of the
    electrocardiogram, Part V: Electrocardiogram changes associated with cardiac chamber hypertrophy, J Am Coll
    Cardiol 2009;53:992-1002, doi:10.1016/j.jacc.2008.12.015.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""


from oset.ecg.morphology._morphology_common import WaveWindowError, as_index, beat_array, smooth, split_signed
from oset.ecg.morphology.wave_notches import wave_notches

DEFAULTS = {
    "part_min_uV": 20.0,         # µV; smallest P part that counts (chosen; no document prints it)
    "notch_min_depth_uV": 15.0,  # µV; smallest notch depth (chosen; no document prints it)
    "smooth_ms": 8.0,            # ms; moving average before the split and the notch search (chosen)
    "p_min_samples": 4,          # count: p_offset must lie at least this many samples after p_onset
}


def p_wave_notches(x, fs, p_onset, p_offset, params=None):
    """Find the notches of one P wave and the largest notch interval.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    p_onset, p_offset : float
        Sample indices (0-based) of the P wave.
    params : dict, optional
        Overrides of `DEFAULTS`.

    Returns
    -------
    dict
        level : the P-onset level (µV); parts : list of {sign, start, end, peak (0-based sample indices), amp_uV,
        notches} (notches as returned by wave_notches); positive_notch, any_notch : bool; max_interval_ms : the
        largest notch interval (ms; NaN without a notch). The key set is fixed.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window);
        when the P wave is missing or shorter than p_min_samples.
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    a, b = as_index(p_onset, n), as_index(p_offset, n)
    if a is None or b is None or b - a < p["p_min_samples"]:
        raise WaveWindowError("p_wave_notches: need p_onset < p_offset inside the beat")
    # Reference level: the raw sample at P onset; split the smoothed P wave into its positive and negative parts.
    base = float(x[a])
    y = smooth(x, fs, p["smooth_ms"])[a:b + 1] - base  # P offset inclusive
    parts = split_signed(y, a, p["part_min_uV"])
    # Notches only (no slurs) in each part, measured against the same P-onset level and with the same smoothing;
    # the notch intervals of all parts are pooled for the largest one.
    for w in parts:
        w["amp_uV"] = w.pop("amp")
        w["notches"] = wave_notches(x, fs, w["start"], w["end"], w["sign"], base,
                                    {"notch_min_depth_uV": p["notch_min_depth_uV"], "find_slurs": False,
                                     "smooth_ms": p["smooth_ms"]})["notches"]
    ints = [q["interval_ms"] for w in parts for q in w["notches"]]
    return {"level": base, "parts": parts,
            "positive_notch": any(w["notches"] for w in parts if w["sign"] > 0),
            "any_notch": any(w["notches"] for w in parts),
            "max_interval_ms": max(ints) if ints else float("nan")}
