"""
ecg_morphology_st_t_12lead - ST segment, T and U wave shape detections and secondary ST-T changes on the average
beats of a delineated 12-lead ECG.

Repolarization is analyzed on the average beat of each lead (over ``delineation["leads"]``). All ST and T levels are
taken against the lead's QRS-onset level, the isoelectric reference of the beat, and the points used are the
delineator's own (before the Bayesian fusion). The analysis runs in three stages:

1. ST segment, from the J point (QRS offset) to the T onset, or to J + 80 ms but not past the T peak when no T onset
   is given (oset.ecg.morphology.st_segment_shape): its curvature (straight, concave up or concave down), its slope
   over the segment ('horizontal or downsloping'), its course in the 100 ms after J (ascending, horizontal or
   descending; the early-repolarisation reading, Macfarlane et al. 2015) and, in V1-V3 and their high intercostal
   positions, the Brugada ST types (coved, saddleback). A convex ('domed') ST elevation is an ST segment that is
   concave downward with the J point above the reference level.
2. T and U waves, from the T onset (else the J point) to the T offset (oset.ecg.morphology.t_wave_morphology): flat
   T (abs(peak T) < 0.1 mV, Rautaharju et al. 2009), symmetric, biphasic, notched and upright T, and tall and
   prominent T against ``tall_t_uv`` and ``prominent_t_uv`` (default 1.0 mV: 'T-wave amplitudes for V2 from 1.0 to
   1.4 mV have been listed as upper normal thresholds in men ... and from 0.7 up to 1.0 mV in women', Rautaharju et
   al. 2009; 1.0 mV is where the two ranges meet, the source prints no single limit). The leads with a delineated U
   peak give the record's T-U fusion ('merged with the T wave') and prominent U wave ('amplitude is greater than
   that of the T wave').
3. Secondary ST-T changes: among the leads with a dominant QRS deflection of at least ``secondary_qrs_min_uv`` and
   a T wave of at least ``secondary_t_min_uv``, the T wave is opposite to the dominant QRS deflection in at least
   ``secondary_min_frac`` of them and in at least ``secondary_min_leads`` leads ('ST and T waves usually opposite in
   direction to QRS', Surawicz et al. 2009), as in bundle branch block and ventricular pre-excitation.

Limits that no cited source prints are marked as such in the parameters.

Revision History:
    2026: First release (ecg-diagnosis project: ecg_diagnosis/delineate/detections/morphology_st_t.py)
    2026: Moved to OSET from ecg-diagnosis
    2026: The global T peak is range-tested after rounding (a peak in the last half sample raised IndexError);
          empirical defaults and the reasons of the T polarity and ST_convex rules documented
    2026: ST_morphology 'coved' needs a J elevation of at least 200 uV (st_segment_shape coved_min_elev_uV,
          Brugada type 1; settable through st_params); before: 50 uV, the type 2 floor
    2026 (v5.1.0): ST_morphology 'coved' is the shape only: J elevation of at least 50 uV (st_segment_shape
          coved_min_elev_uV now defaults to brugada_min_elev_uV); 5.0.0: 200 uV, st_params={"coved_min_elev_uV": 200}
    2026 (v5.1.0): A lead whose T window is shorter than t_min_samples gets None for its T names and the other
          leads are measured (the error of t_wave_morphology stopped the whole record)

Authors:
    Reza Sameni, 2026

References:
    P. M. Rautaharju, B. Surawicz, L. S. Gettes, et al., AHA/ACCF/HRS recommendations for the standardization and
    interpretation of the electrocardiogram, part IV: the ST segment, T and U waves, and the QT interval,
    Circulation 2009;119:e241-e250 (also J Am Coll Cardiol 2009;53:982-991), doi:10.1161/CIRCULATIONAHA.108.191096
    (p. e244: flat T, the upper normal T amplitudes).
    B. Surawicz, R. Childers, B. J. Deal, L. S. Gettes, et al., AHA/ACCF/HRS recommendations for the
    standardization and interpretation of the electrocardiogram, part III: intraventricular conduction
    disturbances, Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095.
    P. W. Macfarlane et al., The early repolarization pattern: a consensus paper, J Am Coll Cardiol
    2015;66:470-477, doi:10.1016/j.jacc.2015.05.033.
    K. Thygesen et al., Fourth universal definition of myocardial infarction (2018), Circulation
    2018;138:e618-e651, doi:10.1161/CIR.0000000000000617.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import DelineationView, is_number, morph, per_lead, qrs_leads
from oset.ecg.morphology.qrs_wave_segments import qrs_wave_segments
from oset.ecg.morphology.st_segment_shape import st_segment_shape
from oset.ecg.morphology.t_wave_morphology import t_wave_morphology

#: The leads of the Brugada ST types: V1-V3 and their positions in the 3rd and 2nd intercostal spaces.
BRUGADA_LEADS = ("V1", "V2", "V3", "V1_ICS3", "V2_ICS3", "V3_ICS3", "V1_ICS2", "V2_ICS2", "V3_ICS2")
#: The per-lead names of the function, in output order.
LEAD_NAMES = ("st_shape", "ST_shape", "ST_after_J_shape", "ST_convex", "ST_morphology", "flat_t", "symmetric_t",
              "T_symmetrical", "T_biphasic", "t_notch", "T_notched", "T_upward_inflected", "tall_T", "T_prominent")


def _t_points(pts):
    """The T points of a lead's average beat.

    (t_start, t_peak, t_offset, absent): T onset, T peak and T offset, each None when not a number; absent is True
    when the delineator delivers the T wave as absent (t_peak present and None), as opposed to not delineated (no
    t_peak key).
    """
    absent = "t_peak" in pts and pts["t_peak"] is None
    tp, toff, ton = pts.get("t_peak"), pts.get("t_offset"), pts.get("t_onset")
    return (ton if is_number(ton) else None, tp if is_number(tp) else None, toff if is_number(toff) else None,
            absent)


def ecg_morphology_st_t_12lead(delineation, fs, *, qrs_window="union", st_params=None, t_params=None, tall_t_uv=1000.0,
                        prominent_t_uv=1000.0, secondary_qrs_min_uv=500.0, secondary_t_min_uv=100.0,
                        secondary_min_frac=0.75, secondary_min_leads=3):
    """ST segment, T and U wave shape detections and secondary ST-T changes of a delineated 12-lead ECG.

    The method (three stages: ST segment, T and U waves, secondary ST-T changes) is described in the module
    docstring.

    Parameters
    ----------
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead; its ECG must be in microvolts (uV): the
        absolute thresholds (``*_uv``, ``*_uV``) are in uV. A delineation built by hand must hold the
        beats (``r_peaks`` and the beats' points in ``named_points``): the average beats and their points are read
        only when it has beats.
    fs : float
        Sampling frequency (Hz).
    qrs_window : {"union", "lead"}, default "union"
        The QRS window of a lead (as ecg_morphology_qrs_12lead): the reference level is at its onset, the J point at
        its offset.
    st_params, t_params : dict, optional
        Overrides of the DEFAULTS of st_segment_shape and t_wave_morphology
        (``from oset.ecg.morphology.st_segment_shape import DEFAULTS``; ``oset.ecg.morphology.st_segment_shape``
        itself is the function).
    tall_t_uv : float or None, default 1000.0
        tall_T: T peak against the QRS-onset level at or above this (µV; the upper normal T amplitude of V2 is
        1.0-1.4 mV in men and 0.7-1.0 mV in women, Rautaharju et al. 2009: 1.0 mV, where the two ranges meet,
        applied to every lead; None: the name is not supplied).
    prominent_t_uv : float or None, default 1000.0
        T_prominent: the same reading (µV; None: not supplied).
    secondary_qrs_min_uv : float, default 500.0
        Smallest dominant QRS deflection of a lead that enters the secondary ST-T test (µV). Not printed in the
        cited source.
    secondary_t_min_uv : float, default 100.0
        Smallest T wave (abs(T peak) against the QRS-onset level) of a lead that enters the test (µV). Not printed
        in the cited source.
    secondary_min_frac : float, default 0.75
        Smallest share of the qualifying leads whose T wave is discordant to the QRS (unitless). Empirical.
    secondary_min_leads : int, default 3
        Smallest number of discordant leads (count). Empirical.

    Returns
    -------
    out : dict
        Always the same keys; per-lead entries are lists over ``leads`` (None where not delineated).

        ``leads`` : tuple of str
            The delineated leads.
        ``st_shape`` : list of str or None
            ST curvature, "straight", "concave_up" or "concave_down".
        ``ST_shape`` : list of str or None
            The slope over the ST segment (st_segment_shape, e.g. 'horizontal or downsloping').
        ``ST_after_J_shape`` : list of str or None
            "ascending", "horizontal" or "descending" (the 100 ms after J).
        ``ST_convex`` : list of bool or None
            Convex ('domed') ST elevation: concave downward with the J point above the reference level.
        ``ST_morphology`` : list of str or None
            Brugada ST type, "coved", "saddleback" or "other" (V1-V3 and their high positions only): the shape, not
            the Brugada type. "coved" and "saddleback" need a J elevation of at least
            st_params["brugada_min_elev_uV"] (default 50 µV); "coved" takes st_params["coved_min_elev_uV"] instead
            when it is given (µV; 200 gives the 5.0.0 label, a coved ST with J >= 2 mm). The type 1 criterion
            ('coved ST-segment elevation >= 2 mm', Antzelevitch et al. 2016, p. 3) is the caller's amplitude test
            on the lead's ST-J level (e.g. STJ_uV of ecg_features_12lead >= 200) beside the shape.
            st_params["saddleback_needs_positive_t"] = False accepts a saddle-back with a negative or flat T
            (default True).
        ``flat_t`` : list of bool or None
            abs(peak T) < 0.1 mV.
        ``symmetric_t``, ``T_symmetrical`` : list of bool or None
            Symmetric T wave (same value).
        ``T_biphasic`` : list of bool or None
            T wave with a positive and a negative part.
        ``t_notch``, ``T_notched`` : list of bool or None
            Notched T wave (same value).
        ``T_upward_inflected`` : list of bool or None
            Upright T wave.
        ``tall_T``, ``T_prominent`` : list of bool or None
            T peak against the QRS-onset level at or above ``tall_t_uv`` and ``prominent_t_uv``.
        ``TU_fusion``, ``U_prominent`` : bool or None
            Record names (see Notes).
        ``secondary_STT_changes`` : bool or None
            Record name.

    Raises
    ------
    ValueError
        For an unknown ``qrs_window``.

    Notes
    -----
    A lead without QRS points, or whose average beat contains NaN, gets None. The ST names need a T onset or T peak
    (the ST end), or a T wave delivered as absent. A T wave delivered as absent is flat, not biphasic, not notched,
    not upright, not tall; its symmetry is None. Without a T peak or T offset the T shapes are None and only the
    height (tall_T, T_prominent) is measured, at the lead's T peak, else at the global T peak. A lead whose T
    window (T onset, else the J point, to the T offset) is shorter than the ``t_min_samples`` of t_wave_morphology
    (4 samples by default) gets None for its T names; the other leads are measured. TU_fusion and
    U_prominent are True when a lead with a U peak shows them, False when U waves were delineated and none was
    found, None when no lead's U wave was delineated. secondary_STT_changes is None without a qualifying lead.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    # Leads whose average beat has a usable QRS window (the reference level is at its onset, J at its offset).
    v = DelineationView(delineation, fs)
    leads = qrs_leads(v, qrs_window)
    sp = {} if st_params is None else dict(st_params)
    tpar = {} if t_params is None else dict(t_params)
    lead_det = {}

    # Stage 1, ST segment: J point (QRS offset) to the T onset, against the QRS-onset level.
    for lead, x, on, off in leads:
        pts = v.avg_points.get(lead) if v.avg_points.get(lead) else {}
        ton, tp, toff, absent = _t_points(pts)
        if ton is None and tp is None and not absent:
            continue                     # no T points: the ST end is not known
        lvl = float(x[mround(on)])       # isoelectric reference: the level at QRS onset
        r = morph(st_segment_shape, x, v.fs, off, sp, st_end=ton, t_peak=tp, level=lvl)
        if r is None:
            continue                     # the lead's beat contains NaN: not delineated
        d = {}
        # Convex ('domed') elevation: concave downward with the J point above the reference level ('J-point elevation
        # and convex ("domed") ST segment elevation': convex upward is concave down, elevation is J above the level).
        # A name the shape function leaves undecided (None) is not set, so the lead reads None for it.
        if r["curvature"] is not None:
            d["st_shape"] = {"straight": "straight", "concave_up": "concave_up",
                             "concave_down": "concave_down"}[r["curvature"]]
            d["ST_convex"] = bool(r["curvature"] == "concave_down" and r["j_uV"] > 0)
        if r["slope"] is not None:
            d["ST_shape"] = r["slope"]
        if r["after_j"] is not None:
            d["ST_after_J_shape"] = r["after_j"]
        if lead in BRUGADA_LEADS and r["brugada"] is not None:
            d["ST_morphology"] = r["brugada"]
        lead_det.setdefault(lead, {}).update(d)

    # Stage 2, T and U waves: T onset (else the J point) to the T offset. tu and up collect, over the leads with a
    # U peak, the T-U fusion and the U taller than T, for the record names.
    tu, up = [], []
    u_looked = False                 # some lead's U wave was delineated (u_peak given, a sample or None)
    for lead, x, on, off in leads:
        pts = v.avg_points.get(lead) if v.avg_points.get(lead) else {}
        ton, tp, toff, absent = _t_points(pts)
        d = lead_det.setdefault(lead, {})
        # A T wave delivered as absent is a flat T (no notch, not biphasic, not upright, not tall); its symmetry is
        # undefined.
        if absent:
            d.update({"flat_t": True, "T_biphasic": False, "t_notch": False, "T_notched": False,
                      "T_upward_inflected": False})
            if tall_t_uv is not None:
                d["tall_T"] = False
            if prominent_t_uv is not None:
                d["T_prominent"] = False
            continue
        if tp is None or toff is None:
            # Without a T peak or offset the shapes are undecided; the height is still read at the lead's T peak, else
            # at the global T peak (when, rounded, it lies in the beat).
            gtp = (v.detection_points if v.detection_points else {}).get("t_peak")
            hp = tp if tp is not None else (gtp if is_number(gtp) and 0 <= mround(gtp) < len(x) else None)
            if hp is not None:
                amp = float(x[mround(hp)] - x[mround(on)])
                if tall_t_uv is not None:
                    d["tall_T"] = bool(amp >= tall_t_uv)
                if prominent_t_uv is not None:
                    d["T_prominent"] = bool(amp >= prominent_t_uv)
            continue
        # T window from the T onset, else from the J point; the U peak (if any) gives the T-U relation.
        lvl = float(x[mround(on)])
        start = ton if ton is not None else off
        u = pts.get("u_peak")
        u_looked = u_looked or "u_peak" in pts
        r = morph(t_wave_morphology, x, v.fs, start, tp, toff, tpar, level=lvl, u_peak=u if is_number(u) else None)
        if r is None:
            continue                     # the lead's beat contains NaN, or its T window is too short: not measured
        d.update({"flat_t": r["flat"], "T_biphasic": r["biphasic"], "t_notch": r["notched"],
                  "T_notched": r["notched"], "T_upward_inflected": r["upright"]})
        if r["symmetric"] is not None:
            d["symmetric_t"] = d["T_symmetrical"] = r["symmetric"]
        if tall_t_uv is not None:
            d["tall_T"] = bool(r["amp_uV"] >= tall_t_uv)
        if prominent_t_uv is not None:
            d["T_prominent"] = bool(r["amp_uV"] >= prominent_t_uv)
        # Only leads where the T-U relation was measurable vote for the record U names.
        if r["tu_merged"] is not None:
            tu.append(r["tu_merged"])
            up.append(r["u_taller"])
    # Assemble the per-lead names over all delineated leads (None where a lead has no value).
    out = {"leads": v.leads}
    for k in LEAD_NAMES:
        out[k] = per_lead(v.leads, {lead: d[k] for lead, d in lead_det.items() if k in d})
    # Record U names: True when some lead shows them, False when U waves were looked for and none was found.
    out["TU_fusion"] = out["U_prominent"] = None
    if tu:
        out["TU_fusion"] = any(tu)
        out["U_prominent"] = any(up)
    elif u_looked:
        out["TU_fusion"] = out["U_prominent"] = False

    # Stage 3, secondary ST-T changes: the T wave against the dominant QRS deflection, in the leads where both are
    # clear. n counts the qualifying leads, disc the discordant ones.
    n, disc = 0, 0
    for _lead, x, on, off in leads:
        pts = v.avg_points.get(_lead) if v.avg_points.get(_lead) else {}
        _, tp, _, _ = _t_points(pts)
        if tp is None:
            continue
        sw = morph(qrs_wave_segments, x, v.fs, on, off)
        if sw is None:
            continue                     # the lead's beat contains NaN: not measured
        w = sw["waves"]
        if not w:
            continue                     # no QRS deflection reaches the wave threshold
        # Largest R (positive wave) and deepest S/Q (negative wave) of the split.
        r = max([q["amp_uV"] for q in w if q["sign"] > 0], default=0.0)
        s = min([q["amp_uV"] for q in w if q["sign"] < 0], default=0.0)
        dom = r if r >= -s else s            # dominant deflection: the larger of R and abs(S), with its sign
        lvl = float(x[mround(on)])
        # T polarity at the T peak, against the QRS-onset level: the T peak is the T wave's largest deviation, so a
        # biphasic T wave is read by its dominant part.
        t = float(np.asarray(x)[mround(tp)] - lvl)
        # Only clear QRS and T deflections qualify; discordant when their signs differ.
        if abs(dom) >= secondary_qrs_min_uv and abs(t) >= secondary_t_min_uv:
            n += 1
            disc += (dom > 0) != (t > 0)
    # Secondary ST-T changes need both a share of the qualifying leads and an absolute number of discordant leads.
    out["secondary_STT_changes"] = (bool(disc >= secondary_min_leads and disc >= secondary_min_frac * n)
                                    if n > 0 else None)
    return out
