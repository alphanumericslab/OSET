"""
wave_notches - Notches and slurs inside one deflection (wave) of an ECG beat: a notch is a reversal of the slope
inside the wave (a local minimum between two local maxima of the rectified wave), a slur a marked flattening of a
limb without reversal (a local minimum of the slope magnitude on a monotone limb).

    found = wave_notches(x, fs, start, end, sign, level, params)

The wave is rectified by its sign (s * (x - level)), smoothed, and searched between `start` and `end`:
- notch: two local maxima with a local minimum between them; depth = smaller maximum minus the minimum; counts when
  the depth reaches `notch_min_depth_uV` and the minimum stays on the wave's side of the level (else the two parts
  are separate waves);
- slur: on the rising limb (start to main peak) or the falling limb (main peak to end), a local minimum of the
  slope magnitude that is at most `slur_slope_ratio` times the largest slope magnitude of that limb on both sides,
  with the slope keeping its sign (no reversal), at a level between the two fractions `slur_level_frac` of the main
  peak; ignored within `edge_ms` of the wave's ends and of its main peak, where every wave flattens;
- plateau: the span from the first to the last sample of the rectified wave at or above `plateau_frac` of its peak
  lasts at least `plateau_ms` (the span may enclose a notch dip; a flat or plateau-topped wave: 'Strict
  definitions, which require monophasic notched or plateau-topped R waves in leads I, aVL, V5, and V6', of LBBB,
  Hancock et al. 2009, AHA/ACCF/HRS recommendations, part V, JACC page 995, section 'Left Bundle-Branch Block'; no
  plateau duration or level is given there). On PTB-XL (60 records each, seed
  4101) the main R of I, aVL, V5, V6 stays above 80 % of its peak for at most 22 ms (95th percentile) in NORM, LVH
  and CRBBB records and for a median 37 ms in CLBBB records; 30 ms lies between them (a choice of this
  implementation).
The literature describes notches and slurs qualitatively (no amplitude or slope limits are printed), so every
limit here is a parameter chosen by this implementation.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: plateau: plateau-topped waves (ecg-diagnosis project)
    2026: A beat that contains NaN raises ValueError("beat contains NaN"); peak_uV is NaN (was 0.0) when the wave
        is too short to measure (fixed key set: NaN for a missing number)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    B. Surawicz et al., AHA/ACCF/HRS Recommendations ... Part III: Intraventricular conduction disturbances,
    Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095 (page e237, 'Complete LBBB', criterion 2:
    'Broad notched or slurred R wave in leads I, aVL, V5, and V6').
    P. W. Macfarlane et al., The early repolarization pattern: a consensus paper, J Am Coll Cardiol
    2015;66:470-477, doi:10.1016/j.jacc.2015.05.033 (notch: a positive deflection inscribed on the QRS slope;
    slur: an abrupt change in slope).
    E. W. Hancock et al., AHA/ACCF/HRS Recommendations ... Part V: Electrocardiogram changes associated with
    cardiac chamber hypertrophy, J Am Coll Cardiol 2009;53:992-1002, doi:10.1016/j.jacc.2008.12.015 (page 995,
    'Left Bundle-Branch Block': monophasic notched or plateau-topped R waves of the strict LBBB definitions).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.morphology._morphology_common import as_index, beat_array, local_extrema, n_of, smooth

DEFAULTS = {
    "smooth_ms": 6.0,              # ms; moving average before the search (chosen)
    "notch_min_depth_uV": 25.0,    # µV; smallest notch depth (chosen)
    "slur_slope_ratio": 0.35,      # slope dip at most this fraction of the limb's steepest slope (chosen)
    "slur_level_frac": (0.1, 0.9), # a slur lies between these fractions of the wave's peak (chosen)
    "edge_ms": 6.0,                # ms; no slur within this distance of the wave ends and of its main peak
    "find_slurs": True,            # False: notches and plateau only
    "plateau_frac": 0.8,           # a plateau: the wave stays >= this fraction of its peak ... (chosen)
    "plateau_ms": 30.0,            # ms; ... for at least this long (None: plateaus not looked for; chosen)
    "wave_min_samples": 3,         # count: the wave must span at least this many samples
    "limb_min_samples": 3,         # count: a limb needs this many samples beyond its two edges for the slur test
}


def wave_notches(x, fs, start, end, sign, level, params=None):
    """Find the notches, slurs and plateau of one wave (deflection) of a beat.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    start, end : float
        First and last sample (0-based, inclusive) of the wave.
    sign : int
        +1 for a positive wave, -1 for a negative wave.
    level : float
        Reference level (µV) the wave is measured against.
    params : dict, optional
        Overrides of `DEFAULTS` (smoothing, notch depth, slur slope ratio and level band, edge exclusion, plateau
        fraction and duration).

    Returns
    -------
    dict
        A fixed key set. peak : index of the main peak (None when the wave is too short); peak_uV : its height
        (rectified, µV; NaN when the wave is too short);
        notches : list of {index (the minimum), depth_uV, peaks (the two maxima), level_uV (signed, against the
        level), interval_ms (between the two maxima)};
        slurs : list of {index, limb ('up' or 'down'), level_uV (signed), slope_ratio};
        plateau : None, or {start, end, dur_ms} of the stretch at or above `plateau_frac` of the peak when it lasts
        at least `plateau_ms`.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window).
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    a, b = as_index(start, n), as_index(end, n)
    s = 1.0 if sign >= 0 else -1.0
    out = {"peak": None, "peak_uV": float("nan"), "notches": [], "slurs": [], "plateau": None}
    if a is None or b is None or b - a < p["wave_min_samples"]:
        return out
    # Smooth a padded stretch around the wave so that the moving average and the gradient at the wave's ends use
    # real samples, not the reflected edges; then rectify by the sign so that the wave is positive.
    pad = n_of(p["smooth_ms"], fs) + 1  # covers the smoothing half-width, + 1 for the gradient
    lo, hi = max(a - pad, 0), min(b + pad + 1, n)  # + 1: b inclusive; clipped into the beat
    y_all = s * (smooth(x[lo:hi], fs, p["smooth_ms"]) - level)
    y = y_all[a - lo:b - lo + 1]  # the wave itself, in indices of the padded stretch
    k_peak = int(np.argmax(y))
    peak_uV = float(y[k_peak])
    out["peak"], out["peak_uV"] = a + k_peak, peak_uV  # main peak of the rectified wave
    # A wave that never rises above the level on its own side has no notch, slur or plateau.
    if peak_uV <= 0:
        return out
    # Plateau: the span from the first to the last sample at or above plateau_frac of the peak.
    if p["plateau_ms"] is not None:
        k = np.flatnonzero(y >= p["plateau_frac"] * peak_uV)
        dur = 1000.0 * (k[-1] - k[0] + 1) / fs  # samples, both ends counted
        if dur >= p["plateau_ms"]:
            out["plateau"] = {"start": a + int(k[0]), "end": a + int(k[-1]), "dur_ms": float(dur)}
    # Notches: each local minimum between two local maxima; it must stay on the wave's side of the level, else the
    # two maxima are separate waves.
    maxima, minima = local_extrema(y)
    for m in minima:
        left = maxima[maxima < m]
        right = maxima[maxima > m]
        if left.size == 0 or right.size == 0:
            continue
        l, r = left[-1], right[0]
        depth = min(y[l], y[r]) - y[m]
        if depth >= p["notch_min_depth_uV"] and y[m] > 0:
            out["notches"].append({"index": a + int(m), "depth_uV": float(depth), "peaks": (a + int(l), a + int(r)),
                                   "level_uV": float(s * y[m]), "interval_ms": 1000.0 * (r - l) / fs})  # signed level
    if not p["find_slurs"]:
        return out
    # Slurs: a dip of the slope magnitude on a monotone limb (rising limb before the main peak, falling limb after).
    d = np.gradient(y_all)[a - lo:b - lo + 1] * fs / 1000.0       # µV per ms
    edge = n_of(p["edge_ms"], fs)
    f_lo, f_hi = p["slur_level_frac"]
    for limb, i0, i1, sgn in (("up", 0, k_peak, 1.0), ("down", k_peak, len(y) - 1, -1.0)):
        if i1 - i0 < 2 * edge + p["limb_min_samples"]:
            continue
        mag = sgn * d[i0:i1 + 1]                     # positive while the limb is monotone
        _, dips = local_extrema(mag)
        for m in dips:
            j = i0 + int(m)
            if j - i0 < edge or i1 - j < edge or abs(j - k_peak) < edge:
                continue
            if mag[m] <= 0:                          # a reversal: a notch, not a slur
                continue
            # The dip is compared with the steepest slope on each side of it within the limb; the smaller one is used.
            before, after = mag[:m].max(initial=0.0), mag[m + 1:].max(initial=0.0)  # 0 when the dip is at a limb end
            ref = min(before, after)
            if ref <= 0:
                continue
            ratio = mag[m] / ref
            frac = y[j] / peak_uV
            if ratio <= p["slur_slope_ratio"] and f_lo <= frac <= f_hi:
                out["slurs"].append({"index": a + j, "limb": limb, "level_uV": float(s * y[j]),  # signed level
                                     "slope_ratio": float(ratio)})
    return out
