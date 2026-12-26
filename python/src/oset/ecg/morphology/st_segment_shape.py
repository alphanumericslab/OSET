"""
st_segment_shape - Shape of the ST segment of one lead of an average beat: slope, curvature (straight, concave
upward, concave downward), the course of the ST segment in the 100 ms after the J point (ascending, horizontal,
descending), and the right-precordial Brugada morphology (coved, saddleback, other).

    res = st_segment_shape(x, fs, j_index, params=None, *, st_end=None, t_peak=None, level=0.0)

- slope: change of the level over the segment (J + `skip_ms` to the ST end); upsloping / horizontal / downsloping
  by +-`horizontal_uV` (no document prints slope limits; the limit is a choice of this implementation).
- curvature: the largest signed deviation of the (smoothed) segment from the chord between its ends ('sagitta');
  straight within +-`straight_uV`, concave upward when below the chord, concave downward (convex, 'domed') above.
- after J: ST level change from the J point to J + `after_j_ms`: 'Horizontal ST segment after J wave (ST-segment
  elevation <= 0.1 mV within 100 ms after J point ...)' (J-wave syndromes consensus report, Antzelevitch et al.
  2016, p. 13, after Tikkanen et al. 2011): ascending when it rises more than `after_j_rise_uV`; descending when it
  falls more than `after_j_fall_uV` (a choice of this implementation); horizontal otherwise.
- Brugada morphology (J-wave syndromes consensus report, p. 3): coved = J elevated by at least
  `coved_min_elev_uV` (default None: the value of `brugada_min_elev_uV`, 50 µV) followed by a descending, convex ST
  without a trough into a negative T (the segment from J to the T peak bulges above its chord by more than
  `coved_convex_uV`: 'coved', 'domed'; 'convex (rounded upward)', Fatemi 2016, p. 46). The label is the shape
  only: the report's type 3 is 'either a saddleback or coved appearance with an ST-segment elevation < 1 mm', so
  a coved ST exists below 2 mm. The type 1 criterion ('coved ST-segment elevation >= 2 mm', 200 µV at J) is an
  amplitude test that the diagnostic rule applies on top of the shape, against its own isoelectric level: test
  `j_uV >= 200` (or the caller's ST-J measurement) beside `brugada == 'coved'`, or pass `coved_min_elev_uV = 200`
  to fold the test into the label (the 5.0.0 behavior). Saddleback (type 2) = J
  elevated by at least `brugada_min_elev_uV` (type 2 'ST-segment elevation >= 0.5 mm', 50 µV), a trough (at least `monotone_tol_uV` below the J
  level and below the T peak) that is itself elevated, at least `saddle_trough_min_uV` above the level (the
  saddle-back's ST segment is an 'ST-segment elevation': J-wave syndromes consensus report, p. 3, type 2 '>= 0.5 mm';
  international criteria for athletes, Drezner et al. 2017, p. 21, types 2 and 3), then a positive T
  ('positive T wave in V2 and variable morphology V1', same page; `saddleback_needs_positive_t` True, the default.
  False accepts any T: the trace must then rise by at least `monotone_tol_uV` after the trough, the hump of the
  saddle, which with a positive T is the T wave itself); other otherwise. The convexity and elevated-trough conditions keep the isoelectric ST after a small terminal notch of a
  normal V2 from being called a saddle-back.

All measures are taken on the beat smoothed by a moving average of `smooth_ms`, against `level`.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: coved needs a convex ST, saddle-back an elevated trough (before: any trough above 0 µV, which made the
        isoelectric ST after a small terminal notch of a normal V2 a saddle-back)
    2026: A beat that contains NaN raises ValueError("beat contains NaN"); a fixed key set: a missing number is NaN
        (was None), a missing point or label None
    2026: Comments and help text
    2026: Python arguments in the MATLAB order: params is the 4th positional argument, st_end, t_peak and level
        keyword-only (Python before: st_end, t_peak, level and params positional, in that order)
    2026: coved_min_elev_uV (default 200 uV, Brugada type 1 'coved ST-segment elevation >= 2 mm'): a coved ST
        needs this J elevation (before: brugada_min_elev_uV, the 50 uV type 2 floor); saddle-back unchanged
    2026 (v5.1.0): coved_min_elev_uV defaults to None, the value of brugada_min_elev_uV (50 uV): 'coved' is the
        shape, and the 2 mm of the type 1 criterion is the caller's amplitude test (5.0.0: 200 uV; pass 200 for
        it). New saddleback_needs_positive_t (default True, as before; False accepts a saddle-back with a
        negative or flat T)

Authors:
    Reza Sameni, 2026

References:
    C. Antzelevitch et al., J-Wave syndromes expert consensus conference report, J Arrhythm 2016;32:315-339,
    doi:10.1016/j.joa.2016.07.002 (pp. 3, 13).
    J. T. Tikkanen et al., Early repolarization: electrocardiographic phenotypes associated with favorable
    long-term outcome, Circulation 2011;123:2666-2673, doi:10.1161/CIRCULATIONAHA.110.014068.
    K. Thygesen et al., Fourth universal definition of myocardial infarction (2018), Eur Heart J
    2019;40:237-269, doi:10.1093/eurheartj/ehy462 ('horizontal or downsloping ST-depression').
    J. A. Drezner et al., International criteria for electrocardiographic interpretation in athletes, Br J Sports
    Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331 (p. 21).
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis, report supervised by R. Sameni,
    2016 (p. 46: the shapes of an elevated ST segment).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.morphology._morphology_common import as_index, beat_array, local_extrema, n_of, smooth

DEFAULTS = {
    "skip_ms": 0.0,               # ms; start of the segment after the J point
    "st_default_ms": 80.0,        # ms; ST end when no T onset is given: J + this, before the T peak (chosen)
    "horizontal_uV": 50.0,        # µV; |level change over the segment| within this: horizontal (chosen)
    "straight_uV": 20.0,          # µV; |sagitta| within this: straight (chosen)
    "after_j_ms": 100.0,          # ms; J-wave consensus report p. 13 'within 100 ms after J point'
    "after_j_rise_uV": 100.0,     # µV; J-wave consensus report p. 13 '<= 0.1 mV'
    "after_j_fall_uV": 50.0,      # µV; fall that makes the course descending (chosen)
    "brugada_min_elev_uV": 50.0,  # µV; saddle-back J elevation; J-wave consensus report p. 3, type 2 '>= 0.5 mm'
    # µV; coved J elevation. None: the value of brugada_min_elev_uV (the shape only; J-wave consensus report p. 3,
    # type 3 'saddleback or coved appearance with an ST-segment elevation < 1 mm'). 200: the type 1 limit ('coved
    # ST-segment elevation >= 2 mm') folded into the label, the default of OSET 5.0.0
    "coved_min_elev_uV": None,
    # True: a saddle-back needs a positive T (J-wave consensus report p. 3, type 2 'positive T wave in V2'). False:
    # any T; the trace must rise by at least monotone_tol_uV after the trough
    "saddleback_needs_positive_t": True,
    "monotone_tol_uV": 15.0,      # µV; a rise smaller than this does not break 'descending' (chosen)
    # uV; a coved ST bulges above the chord from J to the T peak by more than this ('coved', 'domed'; Fatemi 2016,
    # p. 46 'convex (rounded upward)'; the straight_uV limit of the curvature). None: no convexity test
    "coved_convex_uV": 20.0,
    # uV; the trough of a saddle-back lies at least this above the level: its ST segment is elevated (J-wave
    # consensus report p. 3, type 2 'ST-segment elevation >= 0.5 mm'; athletes criteria p. 21, types 2 and 3 'ST
    # segment elevation'). None: > 0
    "saddle_trough_min_uV": 50.0,
    "smooth_ms": 8.0,             # ms; moving average before all measures
    "shape_min_samples": 3,       # count: the shape measures need the endpoints this many sample intervals apart
}


def _saddle_rise(seg, minima, t_amp, p):
    """The rise after the trough of a saddle-back: the positive T peak (the end of `seg`) lies more than
    monotone_tol_uV above the trough; with saddleback_needs_positive_t False, the highest level after the (first
    lowest) trough does, whatever the sign of the T peak."""
    trough = float(seg[minima].min())
    if p["saddleback_needs_positive_t"]:
        return t_amp > 0 and t_amp > trough + p["monotone_tol_uV"]
    k = int(minima[int(np.argmin(seg[minima]))])
    return float(np.max(seg[k:])) > trough + p["monotone_tol_uV"]


def st_segment_shape(x, fs, j_index, params=None, *, st_end=None, t_peak=None, level=0.0):
    """Describe the ST segment of one lead: slope, curvature, course after the J point and Brugada morphology.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    j_index : float
        The J point (QRS offset), sample index (0-based).
    params : dict, optional
        Overrides of `DEFAULTS` (units in the key names: _ms in ms, _uV in µV), e.g. brugada_min_elev_uV (50 µV,
        the J elevation of a saddle-back, type 2), coved_min_elev_uV (µV, the J elevation of a coved ST; None,
        the default, takes brugada_min_elev_uV; 200 is the type 1 limit and the default of OSET 5.0.0) and
        saddleback_needs_positive_t (bool, default True; False accepts a saddle-back with a negative or flat T).
    st_end : float, keyword-only, optional
        End of the ST segment (T onset; sample index, 0-based). None (default): J + st_default_ms, but not past the
        T peak.
    t_peak : float, keyword-only, optional
        T peak (sample index, 0-based); needed for the Brugada morphology; None (default) for none.
    level : float, keyword-only
        Reference level (µV; the QRS-onset level); default 0.

    Returns
    -------
    dict
        j_uV, end_uV, change_uV : levels against `level` and their difference; slope : 'upsloping' / 'horizontal' /
        'downsloping'; sagitta_uV and curvature : 'straight' / 'concave_up' / 'concave_down'; after_j :
        'ascending' / 'horizontal' / 'descending' (None when the beat ends earlier); brugada : 'coved' /
        'saddleback' / 'other' (None without a T peak; the shape only: Brugada type 1 also needs j_uV >= 200 µV,
        which the caller tests). The key set is fixed: end_uV, change_uV and sagitta_uV
        are NaN, and slope and curvature None, when the endpoints of the segment are fewer than
        `shape_min_samples` sample intervals apart (the default of 3 requires 4 samples, both endpoints included).

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window);
        "the J point is required" when `j_index` is None or not finite.
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    j = as_index(j_index, n)
    tp = as_index(t_peak, n)
    if j is None:
        raise ValueError("st_segment_shape: the J point is required")
    y = smooth(x, fs, p["smooth_ms"]) - level
    # Segment: J + skip_ms to the T onset; without a T onset, J + st_default_ms but not past the T peak.
    a = min(j + n_of(p["skip_ms"], fs), n - 1)  # clipped into the beat
    e = as_index(st_end, n)
    if e is None:
        e = j + n_of(p["st_default_ms"], fs)
        if tp is not None and tp > j:
            e = min(e, tp)
    e = min(e, n - 1)  # clipped into the beat
    out = {"j_uV": float(y[j]), "end_uV": float("nan"), "change_uV": float("nan"), "slope": None,
           "sagitta_uV": float("nan"),
           "curvature": None, "after_j": None, "brugada": None}
    # Slope and curvature: the end-to-end change, and the largest signed deviation from the chord (the sagitta;
    # positive above the chord, where the segment bulges upward: 'concave_down').
    if e - a >= p["shape_min_samples"]:
        seg = y[a:e + 1]
        chord = np.linspace(seg[0], seg[-1], len(seg))
        dev = seg - chord
        k = int(np.argmax(np.abs(dev)))
        sag = float(dev[k])
        ch = float(seg[-1] - seg[0])
        out.update(end_uV=float(seg[-1]), change_uV=ch, sagitta_uV=sag)
        out["slope"] = "horizontal" if abs(ch) <= p["horizontal_uV"] else ("upsloping" if ch > 0 else "downsloping")
        out["curvature"] = ("straight" if abs(sag) <= p["straight_uV"]
                            else ("concave_down" if sag > 0 else "concave_up"))
    # Course after J: the level change from J to J + after_j_ms (rise limit printed, 0.1 mV; fall limit chosen).
    k = j + n_of(p["after_j_ms"], fs)
    if k < n:  # J + after_j_ms must lie inside the beat
        ch = float(y[k] - y[j])
        out["after_j"] = ("ascending" if ch > p["after_j_rise_uV"]
                          else "descending" if ch < -p["after_j_fall_uV"] else "horizontal")
    # Brugada morphology on the segment from J to the T peak (needs a T peak at least 3 samples after J: local extrema
    # and a monotone test need four samples; J to T peak is physiologically 100 ms or more, so this excludes only
    # degenerate input).
    if tp is not None and tp > j + 2:
        seg = y[j:tp + 1]
        t_amp = float(y[tp])
        elevated = seg[0] >= p["brugada_min_elev_uV"]        # type 2 floor (saddle-back)
        # Coved floor: by default that of the saddle-back (the shape only; the 2 mm of type 1 is the caller's test)
        cmin = p["brugada_min_elev_uV"] if p["coved_min_elev_uV"] is None else p["coved_min_elev_uV"]
        coved_elevated = seg[0] >= cmin
        _, minima = local_extrema(seg)
        # Descending: the trace never rises more than monotone_tol_uV above its running minimum.
        run_min = np.minimum.accumulate(seg)
        descending = bool(np.all(seg - run_min <= p["monotone_tol_uV"]))
        # A coved ST is convex ('domed', rounded upward): the segment from J to the T peak bulges above
        # its chord by more than `coved_convex_uV`; a saddle-back's ST (its trough) is itself elevated, at least
        # `saddle_trough_min_uV` above the level (None: no convexity test, and a trough above 0 µV suffices)
        cv = p["coved_convex_uV"]
        convex = cv is None or float(np.max(seg - np.linspace(seg[0], seg[-1], len(seg)))) > cv
        tr = p["saddle_trough_min_uV"]  # None: a trough above 0 µV suffices
        trough_min = 0.0 if tr is None else tr
        if coved_elevated and t_amp < 0 and descending and convex:
            out["brugada"] = "coved"
        # Saddle-back: an elevated trough lying at least monotone_tol_uV below both the J level and the positive T
        # peak; with saddleback_needs_positive_t False, below the highest level after the trough (any T).
        elif elevated and minima.size and seg[minima].min() > trough_min and \
                seg[0] > seg[minima].min() + p["monotone_tol_uV"] and _saddle_rise(seg, minima, t_amp, p):
            out["brugada"] = "saddleback"
        else:
            out["brugada"] = "other"
    return out
