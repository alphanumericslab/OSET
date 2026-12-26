"""
t_wave_morphology - Shape descriptors of the T wave of one lead of an average beat: peak amplitudes of its
positive and negative parts, flat, upright, biphasic, symmetric, notched; and the T-U relation when a U wave is
given (merged, U taller than T).

    res = t_wave_morphology(x, fs, t_start, t_peak, t_offset, params=None, *, level=0.0, u_peak=None)

- flat: the peak T amplitude between -`flat_uV` and +`flat_uV` ('flat when the peak T-wave amplitude is between
  0.1 and -0.1 mV', Rautaharju et al. 2009, AHA/ACCF/HRS recommendations, part IV, p. 4);
- upright: the positive part is the larger one and reaches `upright_min_uV` (a choice of this implementation);
- biphasic: a positive and a negative part, each at least `biphasic_min_uV` (100 µV: international criteria for
  athletes, Drezner et al. 2017, p. 14, "biphasic T waves where the negative portion is >= 1 mm in depth"; the same
  limit for the positive part is a choice of this implementation);
- symmetric: the dominant part's half-amplitude widths before and after its peak agree within
  `symmetry_min_ratio` (shorter / longer; a choice of this implementation: the literature uses 'symmetrical'
  qualitatively, AHA/ACCF/HRS recommendations, part IV, p. 4; fourth universal definition of myocardial
  infarction, p. 35);
- notched: a notch inside the dominant part (oset.ecg.morphology.wave_notches, notches only);
- with `u_peak`: tu_merged when the trough between the T and U peaks stays above `tu_merge_frac` of the smaller of
  the two (this implementation's reading of 'merged with the T wave', AHA/ACCF/HRS recommendations, part IV, p. 5);
  u_taller when the U amplitude exceeds the T amplitude ('its amplitude is greater than that of the T wave', ibid.,
  p. 5).

All T levels are taken on the beat smoothed by a centered moving average (`smooth_ms`) against `level` (the
QRS-onset level), over the window `t_start` to `t_offset`.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A beat with a NaN sample raises ValueError("beat contains NaN"); sym_ratio is NaN (was None) when a half
        width is not found (fixed key set); t_peak documented as used only for the T-U relation
    2026: Python arguments in the MATLAB order: params is the 6th positional argument, level and u_peak keyword-only
        (Python before: level 6th and params 7th positional)
    2026 (v5.1.0): The error of a missing or too short window is a WaveWindowError (a ValueError; same message),
        which the 12-lead detectors read as "lead not measured". Levels on a threshold: see _morphology_common

Authors:
    Reza Sameni, 2026

References:
    P. M. Rautaharju, B. Surawicz, L. S. Gettes, AHA/ACCF/HRS Recommendations for the standardization and
    interpretation of the electrocardiogram, Part IV: The ST segment, T and U waves, and the QT interval,
    Circulation 2009;119:e241-e250, doi:10.1161/CIRCULATIONAHA.108.191096.
    J. A. Drezner et al., International criteria for electrocardiographic interpretation in athletes, Br J Sports
    Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331.
    K. Thygesen et al., Fourth universal definition of myocardial infarction (2018), Eur Heart J
    2019;40:237-269, doi:10.1093/eurheartj/ehy462 (page cited in the author accepted manuscript).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.morphology._morphology_common import WaveWindowError, as_index, beat_array, smooth
from oset.ecg.morphology.wave_notches import wave_notches

DEFAULTS = {
    "flat_uV": 100.0,           # µV; AHA/ACCF/HRS part IV p. 4 'between 0.1 and -0.1 mV'
    "upright_min_uV": 100.0,    # µV; chosen
    "biphasic_min_uV": 100.0,   # µV; athletes criteria p. 14 "negative portion is >= 1 mm", both parts (chosen)
    "symmetry_min_ratio": 0.9,  # chosen (PTB-XL NORM: median 0.82, 75th percentile 0.90)
    "symmetry_level": 0.5,      # the widths are measured at this fraction of the peak (chosen)
    "notch_min_depth_uV": 20.0, # µV; chosen
    "tu_merge_frac": 0.5,       # fraction of the smaller of T and U (chosen)
    "smooth_ms": 8.0,           # ms; moving average before all measures
    "t_min_samples": 4,         # count: t_offset must lie at least this many samples after t_start
}


def _half_widths(y, k, frac=0.5):
    """Widths (samples) before and after the peak `k` of `y` at `frac` of its height (for the T-wave symmetry test).

    Returns (left width, right width, left found, right found): a side is found when the trace falls to the level
    inside `y` (or its edge sample is at or below it); otherwise the width runs to the edge and is not valid.
    """
    # Walk outwards from the peak until the trace is no longer above the level.
    h = frac * y[k]
    i = k
    while i > 0 and y[i] > h:
        i -= 1
    j = k
    while j < len(y) - 1 and y[j] > h:
        j += 1
    return k - i, j - k, i > 0 or y[0] <= h, j < len(y) - 1 or y[-1] <= h  # flags: crossing found


def t_wave_morphology(x, fs, t_start, t_peak, t_offset, params=None, *, level=0.0, u_peak=None):
    """Describe the T wave of one lead: amplitudes, flat, upright, biphasic, symmetric, notched, and the T-U relation.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    t_start : float
        Start of the T search (T onset, or the J point), sample index (0-based).
    t_peak : float or None
        T peak (sample index); used only for the T-U relation (with `u_peak`). The T window is
        `t_start` to `t_offset`; the T levels are measured over it, not at `t_peak`.
    t_offset : float
        T offset (sample index, 0-based).
    params : dict, optional
        Overrides of `DEFAULTS`.
    level : float, keyword-only
        Reference level (µV; the QRS-onset level); default 0.
    u_peak : float, keyword-only, optional
        U peak (sample index, 0-based); None (default) for none.

    Returns
    -------
    dict
        pos_uV, neg_uV : the largest positive and negative T levels (>= 0 and <= 0); amp_uV : the dominant one
        (signed); flat, upright, biphasic, symmetric (None when a half width cannot be found), notched : bool;
        sym_ratio (NaN when a half width cannot be found); tu_merged, u_taller (None without u_peak, or
        without t_peak, or when the U peak is not after the T peak). The key set is fixed.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window);
        when `t_start` or `t_offset` is missing or `t_offset` is less than t_min_samples after `t_start`.
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    a, b = as_index(t_start, n), as_index(t_offset, n)
    if a is None or b is None or b - a < p["t_min_samples"]:
        raise WaveWindowError("t_wave_morphology: need t_start < t_offset inside the beat")
    y = smooth(x, fs, p["smooth_ms"]) - level
    seg = y[a:b + 1]
    # Largest positive and negative levels in the T window; the dominant part is the larger one (ties: positive).
    pos, neg = float(max(seg.max(), 0.0)), float(min(seg.min(), 0.0))  # 0 when the window has no part of that sign
    amp = pos if pos >= -neg else neg
    s = 1 if amp >= 0 else -1
    # Symmetry: half-amplitude widths of the rectified dominant part around its peak.
    k = int(np.argmax(s * seg))
    up_w, down_w, ok_up, ok_down = _half_widths(s * seg, k, p["symmetry_level"])
    sym_ratio = (min(up_w, down_w) / max(up_w, down_w)) if (ok_up and ok_down and max(up_w, down_w) > 0) \
        else float("nan")
    # Notches only (no slurs) in the dominant part, over the whole T window.
    nt = wave_notches(x, fs, a, b, s, level, {"notch_min_depth_uV": p["notch_min_depth_uV"], "find_slurs": False,
                                                 "smooth_ms": p["smooth_ms"]})
    out = {"pos_uV": pos, "neg_uV": neg, "amp_uV": float(amp),
           "flat": bool(abs(amp) < p["flat_uV"]),
           "upright": bool(pos >= -neg and pos >= p["upright_min_uV"]),
           "biphasic": bool(pos >= p["biphasic_min_uV"] and -neg >= p["biphasic_min_uV"]),
           "sym_ratio": sym_ratio,
           "symmetric": None if np.isnan(sym_ratio) else bool(sym_ratio >= p["symmetry_min_ratio"]),
           "notched": bool(nt["notches"]), "tu_merged": None, "u_taller": None}
    # T-U relation: only when the U peak lies after the T peak.
    u = as_index(u_peak, n)
    tp = as_index(t_peak, n)
    if u is not None and tp is not None and u > tp + 1:  # at least one sample between the peaks
        t_amp, u_amp = float(y[tp]), float(y[u])
        # Trough between the peaks: the minimum for a positive U, the maximum for a negative U.
        trough = float(y[tp:u + 1].min()) if u_amp > 0 else float(-(-y[tp:u + 1]).min())
        smaller = min(abs(t_amp), abs(u_amp))
        out["tu_merged"] = bool(u_amp > 0 and t_amp > 0 and trough >= p["tu_merge_frac"] * smaller)
        out["u_taller"] = bool(abs(u_amp) > abs(t_amp))
    return out
