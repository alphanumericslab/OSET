"""
ecg_morphology_qrs_12lead - QRS shape detections of the average beats of a delineated 12-lead ECG: delta wave, the QRS waves
with their notches and slurs, broad and monophasic waves, the end-QRS notch or slur (J wave), the epsilon wave, the
precordial transition, the terminal QRS axis and the bizarre QRS.

Per lead (over ``delineation["leads"]``), from the lead's average beat; the QRS window is the earliest of the lead's
and the global QRS onset to the latest of the two offsets (``qrs_window`` "union": a lead's own points can cut a
slow terminal S wave or a delta wave), or the lead's own points ("lead"):

- delta_wave (the common delta-wave test of oset.ecg.morphology.qrs_delta_wave, from the global QRS onset by
  default, ``delta_onset``), delta_wave_amp_uV (lead II, 0 without a delta wave), delta_wave_polarity (II, III,
  aVF; the accessory-pathway localisation variables of Fitzpatrick et al. 1994), delta_wave_confidence_pct (the
  share of the record's beats whose own QRS passes the test in the lead, in percent, rounded to
  ``delta_confidence_step_pct``);
- the QRS waves (oset.ecg.morphology.qrs_wave_segments) and their notches and slurs (wave_notches): broad_r (the
  largest positive wave lasts at least ``broad_r_ms``), broad_S (an S wave longer than the R wave or than
  ``broad_s_ms``: 'S wave of greater duration than R wave or greater than 40 ms in leads I and V6', Surawicz et al. 2009;
  in a lead without an R wave, e.g. a QS complex, only ``broad_s_ms`` applies),
  monophasic_R (one positive wave, no negative wave of ``monophasic_neg_uv``), prominent_R (R taller than S is
  deep), qrs_m_or_w_shape (two or more positive peaks, or negative troughs), qrs_notch ("+" a notch or slur in a
  positive wave, "-" in a negative wave, "none"), qrs_notched (a notch in any wave, or an R' wave),
  QRS_notch_after_R_peak, R_notch, r_notch_count, R_notched_or_slurred (the largest positive wave has a notch or
  slur, or is plateau-topped with ``plateau_is_slur``, whatever its width) and R_broad_notched_slurred (the same R is
  also broad, broad_r: 'monophasic notched or plateau-topped R waves', Hancock et al. 2009);
- J_wave_kind ("notch", "slur", "none"; oset.ecg.morphology.terminal_qrs_notch_slur, Macfarlane et al. 2015),
  Jp_amp_uV (Jp against the QRS-onset level, 0 without one), end_qrs_notch_or_slur, end_qrs_notch_amp_uV (the Jo
  level, 0 without one);
- epsilon_wave (V1-V3; oset.ecg.morphology.epsilon_wave_detect from the QRS offset to the T onset).

Record: delta_wave_frontal_axis_deg (from the delta levels of I and aVF), delta_wave_beats_count (beats whose own
QRS passes the delta test in ``beat_delta_min_leads`` leads), QRS_equiphasic (every limb lead equiphasic within
``equiphasic_tol``), qrs_transition (oset.ecg.morphology.precordial_transition), tall_biphasic_RS_several_leads (an
equiphasic lead with R + |S| of at least ``tall_rs_uv``, the Katz-Wachtel voltage, in ``tall_rs_min_leads``
leads), QRS_bizarre (the Brugada criteria of ventricular origin: no RS complex in V1-V6, or an RS interval above
``bizarre_rs_interval_ms`` in a precordial lead with one, i.e. the longest RS interval of V1-V6 is above it;
Brugada et al. 1991; the RS complex and its interval are those of oset.ecg.morphology.rs_interval with
``bizarre_rs_definition``: by default an R wave followed by an S wave only, so that QR, QRS, QS, monophasic R and
rSR' complexes are not RS complexes, measured from the onset of the R wave to the nadir of the S wave),
QRS_terminal_axis_deg (the frontal axis of the mean level over the last ``terminal_ms`` of the QRS in I and aVF).

A lead without QRS points, or a test that cannot be applied, leaves the name missing (never guessed). The points
read are the delineator's own (before the Bayesian fusion). Limits that no cited source prints
are marked as such in the parameters.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/delineate/detections/morphology_qrs.py); moved to OSET
    2026: The precordial transition gets V1 up to the first missing lead (with V5 missing, V6 was passed as V5);
          beat_delta_pad_ms exposed as a parameter (default unchanged); empirical defaults marked as such
    2026: R_notched_or_slurred is a notched or slurred (or plateau-topped) R of any width; it was the same as
          R_broad_notched_slurred (broad R only), which is unchanged
    2026 (v5.1.0): broad_S: the comparison with the R wave applies only when the lead has an R wave (every QS
          complex and every S wave of a lead without R was broad, whatever its width); help: delta_wave_polarity
          can be 0 (isoelectric)
    2026 (v5.1.0): QRS_bizarre: the RS complex of Brugada et al. 1991 (rs_interval, rs_definition "brugada": no Q
          wave before the R wave, no R' after the S wave; a qRS or rSR' complex was counted as an RS complex and
          the interval of a qRS complex included its Q wave); bizarre_rs_definition "any_r_then_s" gives the 5.0.0
          behavior

Authors:
    Reza Sameni, 2026

References:
    B. Surawicz et al., AHA/ACCF/HRS Recommendations for the standardization and interpretation of the ECG, part
    III: intraventricular conduction disturbances, Circulation 2009;119:e235-e240.
    doi:10.1161/CIRCULATIONAHA.108.191095 (p. e237: RBBB, the broad S wave).
    E. W. Hancock et al., AHA/ACCF/HRS Recommendations for the standardization and interpretation of the ECG, part
    V: electrocardiogram changes associated with cardiac chamber hypertrophy, J Am Coll Cardiol 2009;53:992-1002.
    doi:10.1016/j.jacc.2008.12.015 (p. 995: the LBBB definitions).
    P. Brugada, J. Brugada, L. Mont, J. Smeets, E. W. Andries, A new approach to the differential diagnosis of a
    regular tachycardia with a wide QRS complex, Circulation 1991;83(5):1649-1659. doi:10.1161/01.CIR.83.5.1649
    (the RS complex, the RS interval and its 100 ms limit).
    P. W. Macfarlane et al., The early repolarization pattern: a consensus paper, J Am Coll Cardiol
    2015;66:470-477. doi:10.1016/j.jacc.2015.05.033.
    N. Owsianka et al., Electrocardiographic markers of hypertrophy in children: revisiting R/S overlap and the
    Katz-Wachtel phenomenon, Front Pediatr 2025;13:1713053. doi:10.3389/fped.2025.1713053 (Katz-Wachtel voltage,
    5.0 mV).
    J. A. Drezner et al., International criteria for electrocardiographic interpretation in athletes: consensus
    statement, Br J Sports Med 2017;51:704-731. doi:10.1136/bjsports-2016-097331 (epsilon wave, V1-V3).
    A. P. Fitzpatrick, R. P. Gonzales, M. D. Lesh, G. W. Modin, R. J. Lee, M. M. Scheinman, New algorithm for the
    localization of accessory atrioventricular connections using a baseline electrocardiogram, J Am Coll Cardiol
    1994;23:107-116. doi:10.1016/0735-1097(94)90508-8 (delta wave amplitude in II, polarities in II, III and aVF,
    frontal axis).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import (
    MS_PER_S,
    DelineationView,
    is_number,
    morph,
    per_lead,
    per_lead_float,
    qrs_leads,
)
from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.morphology.epsilon_wave_detect import epsilon_wave_detect
from oset.ecg.morphology.precordial_transition import precordial_transition
from oset.ecg.morphology.qrs_delta_wave import qrs_delta_wave
from oset.ecg.morphology.qrs_wave_segments import qrs_wave_segments
from oset.ecg.morphology.rs_interval import rs_interval
from oset.ecg.morphology.terminal_qrs_notch_slur import terminal_qrs_notch_slur
from oset.ecg.morphology.wave_notches import wave_notches

PERCENT = 100.0             # % per unit
LIMB = ("I", "II", "III", "aVR", "aVL", "aVF")
PRECORDIAL = ("V1", "V2", "V3", "V4", "V5", "V6")
#: the precordial leads needed for the transition: V1-V4
TRANSITION_LEADS = PRECORDIAL[:4]
#: 'in leads V1-V3' (Drezner et al. 2017)
EPSILON_LEADS = ("V1", "V2", "V3")
#: the per-lead names of the function, by kind
LEAD_FLAGS = ("delta_wave", "broad_r", "broad_S", "monophasic_R", "prominent_R", "qrs_m_or_w_shape", "qrs_notched",
              "QRS_notch_after_R_peak", "R_notch", "R_notched_or_slurred", "R_broad_notched_slurred",
              "end_qrs_notch_or_slur", "epsilon_wave")
LEAD_LABELS = ("qrs_notch", "J_wave_kind")
LEAD_NUMBERS = ("delta_wave_amp_uV", "delta_wave_polarity", "delta_wave_confidence_pct", "r_notch_count",
                "Jp_amp_uV", "end_qrs_notch_amp_uV")
#: the record names of the function
RECORD_NAMES = ("delta_wave_frontal_axis_deg", "delta_wave_beats_count", "QRS_equiphasic", "qrs_transition",
                "tall_biphasic_RS_several_leads", "QRS_bizarre", "QRS_terminal_axis_deg")
RECORD_NUMBERS = ("delta_wave_frontal_axis_deg", "delta_wave_beats_count", "QRS_terminal_axis_deg")


def _r_s(waves):
    """Largest R height (uV, >= 0) and largest S depth (uV, <= 0) of the QRS waves of a lead.

    Every positive wave counts as R; every negative wave but the Q wave counts as S (a QS complex counts as S): by
    the naming of qrs_wave_segments a negative wave before the first R is Q and those after it are S, S', and a QS
    complex has no R, so its depth is the S depth of R/S. 0 when the lead has no such wave.
    """
    r = max([w["amp_uV"] for w in waves if w["sign"] > 0], default=0.0)
    s = min([w["amp_uV"] for w in waves if w["sign"] < 0 and w["name"] != "Q"], default=0.0)
    return r, s


def _beat_delta_flags(v, dp, pad_ms):
    """The delta-wave test applied to every beat, for the beat count and the per-lead confidence.

    beats x leads booleans: the beat's own QRS (its points on the filtered signal, the segment padded by
    ``pad_ms`` (ms) on both sides so that the test sees the baseline before the upstroke) passes the delta test
    of qrs_delta_wave in the lead. Beats without QRS points, or with NaN in any lead, are not counted. None without
    the filtered signal or when no beat is counted.
    """
    if v.signals is None or not v.beats:
        return None
    pad = mround(pad_ms * v.fs / MS_PER_S)
    rows = []
    # the beat's own QRS points, on the record axis
    for b in v.beats:
        pts = b.get("points") if b.get("points") else {}
        on, off = pts.get("qrs_onset"), pts.get("qrs_offset")
        if not (is_number(on) and is_number(off) and off > on):
            continue
        lo, hi = mround(max(on - pad, 0)), mround(min(off + pad, v.signals.shape[1] - 1))
        row = [morph(qrs_delta_wave, v.signals[i, lo:hi + 1], v.fs, on - lo, off - lo, dp)
               for i in range(len(v.leads))]
        if any(r is None for r in row):
            continue                                  # a lead of the beat contains NaN: the beat is not counted
        rows.append([bool(r["present"]) for r in row])
    return np.asarray(rows, bool) if rows else None


def _bizarre(rsi, reading, rs_interval_ms):
    """QRS_bizarre: a QRS whose precordial shape is that of ventricular origin by the Brugada criteria.

    'absence of an RS complex in all precordial leads', or 'When an RS complex is present in one or more
    precordial leads, an RS interval of more than 100 msec' (Brugada et al. 1991; ``rs_interval_ms``): 'When an RS
    complex was present in more than one precordial lead, the longest RS interval in any precordial lead was
    measured', so the test is that of the longest RS interval of V1-V6. ``rsi`` is {lead: rs_interval result}
    (which complexes are RS complexes is decided there). The QRS width of the statement is not part of this
    test. None with ``reading`` None or without all six precordial leads split into waves; ValueError for an
    unknown reading.
    """
    if reading is None or not all(lead in rsi for lead in PRECORDIAL):
        return None
    if reading != "brugada1991":
        raise ValueError(f"bizarre_reading: unknown reading {reading!r}")
    with_rs = [rsi[lead]["interval_ms"] for lead in PRECORDIAL if rsi[lead]["rs"]]
    # No RS complex in any precordial lead, or the longest RS interval above the limit.
    return bool(not with_rs or max(with_rs) > rs_interval_ms)


def _terminal_axis(v, terminal_ms):
    """Frontal axis (deg) of the terminal QRS forces on the record's QRS window.

    In I and aVF, the mean level over the last ``terminal_ms`` before the global QRS offset, against the level at
    the global QRS onset, is the projection of the terminal QRS vector on the lead; the two give the frontal axis
    (ecg_frontal_axis). None without global QRS points, without leads I and aVF, or with an undefined axis.
    """
    g = v.detection_points if v.detection_points else {}
    on, off = g.get("qrs_onset"), g.get("qrs_offset")
    if not (is_number(on) and is_number(off) and off > on) or "I" not in v.avg or "aVF" not in v.avg:
        return None
    k = mround(terminal_ms * v.fs / MS_PER_S)
    on, off = mround(on), mround(off)
    lo = max(off - k, on)                       # a QRS shorter than terminal_ms: the whole QRS
    vals = [float(np.mean(np.asarray(v.avg[lead])[lo:off + 1]) - np.asarray(v.avg[lead])[on]) for lead in ("I", "aVF")]
    a = ecg_frontal_axis(*vals)
    return a if math.isfinite(a) else None


def ecg_morphology_qrs_12lead(delineation, fs, *, qrs_window="union", delta_params=None, waves_params=None,
                       notch_params=None, jwave_params=None, epsilon_params=None, delta_onset="global",
                       beat_delta_min_leads=3, broad_r_ms=70.0, broad_s_ms=40.0, monophasic_neg_uv=50.0,
                       equiphasic_tol=0.2, transition_tol=0.1, terminal_ms=40.0, tall_rs_uv=5000.0,
                       tall_rs_min_leads=3, bizarre_reading="brugada1991", bizarre_rs_interval_ms=100.0,
                       delta_confidence_step_pct=10.0, plateau_is_slur=True, beat_delta_pad_ms=50.0,
                       bizarre_rs_definition="brugada"):
    """QRS shape detections of the average beats of a delineated 12-lead ECG.

    Method. Each lead's average beat is analyzed in its QRS window (``qrs_window``) in four stages.
    (1) Delta wave: the slurred initial upstroke of ventricular pre-excitation is tested from the global QRS
    onset, where the pre-excited activation starts (a lead's own onset can lie after its delta wave), by
    qrs_delta_wave (levels a fixed time after the onset against fractions of the peak level); the test is also
    run on every beat's own QRS, giving the number of beats with a delta wave in ``beat_delta_min_leads`` leads and
    the per-lead share of such beats. (2) QRS waves: the QRS is split against its onset level into its deflections
    (Q, R, S, R', S'; qrs_wave_segments), and each wave is searched for notches (a reversal of the slope inside the
    wave) and slurs (a marked flattening without reversal; wave_notches). The per-lead shape names follow from the
    waves and their notches: broad, monophasic and prominent R, broad S (RBBB, Surawicz et al. 2009), M or W shape, notched R
    and the 'monophasic notched or plateau-topped R waves' of LBBB (Hancock et al. 2009); and record names from the
    R and S amplitudes: equiphasic limb leads, the precordial transition, tall biphasic R/S complexes (the
    Katz-Wachtel voltage), the bizarre QRS of ventricular origin (Brugada et al. 1991) and the terminal QRS axis.
    (3) J wave: a notch or slur on the downslope of the terminal R wave, with its Jo and Jp levels
    (terminal_qrs_notch_slur; Macfarlane et al. 2015). (4) Epsilon wave: a small deflection between the QRS end and
    the T onset in V1-V3 (epsilon_wave_detect; Drezner et al. 2017).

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
        The QRS window of a lead: the union of its own and the global QRS points, or its own.
    delta_params, waves_params, notch_params, jwave_params, epsilon_params : dict, optional
        Overrides of the DEFAULTS of qrs_delta_wave, qrs_wave_segments, wave_notches, terminal_qrs_notch_slur and
        epsilon_wave_detect (e.g. ``from oset.ecg.morphology.qrs_delta_wave import DEFAULTS``;
        ``oset.ecg.morphology.qrs_delta_wave`` itself is the function).
    delta_onset : {"global", "lead"}, default "global"
        QRS onset of the delta test: the global one (where the pre-excited activation starts) or the lead's.
    beat_delta_min_leads : int, default 3
        A beat with a delta wave passes the test in at least this many leads (count; no source gives the count of
        leads for a beat; 3, the record-level 'three or more of 12 leads' applied to one beat).
    beat_delta_pad_ms : float, default 50.0
        Margin added on both sides of a beat's own QRS for its delta test, so that the test sees the baseline before
        the upstroke (ms). Empirical (no record).
    broad_r_ms : float, default 70.0
        A broad R wave lasts at least this (ms; between the R widths of PTB-XL normal and LBBB records).
    broad_s_ms : float, default 40.0
        A broad S wave lasts longer than this (ms; RBBB, Surawicz et al. 2009).
    monophasic_neg_uv : float, default 50.0
        A monophasic R has no negative wave this deep (uV; not printed in the cited source). Empirical (no record).
    equiphasic_tol : float, default 0.2
        Equiphasic: abs(R - abs(S)) at most this times (R + abs(S)) (unitless; not printed in the cited source).
        Empirical (no record).
    transition_tol : float, default 0.1
        Tolerance of precordial_transition (unitless).
    terminal_ms : float, default 40.0
        The terminal QRS: its last this many ms (ms; the cited source does not say which part is terminal).
    tall_rs_uv : float or None, default 5000.0
        Tall biphasic R/S: R + abs(S) at least this (uV; the Katz-Wachtel 5.0 mV; None: not supplied).
    tall_rs_min_leads : int, default 3
        'Several leads' (count; the cited source prints no number).
    bizarre_reading : {"brugada1991", None}, default "brugada1991"
        The reading of QRS_bizarre (None: not supplied).
    bizarre_rs_interval_ms : float, default 100.0
        RS interval of ventricular origin (ms; 'an RS interval of more than 100 msec in one precordial lead',
        Brugada et al. 1991, doi:10.1161/01.CIR.83.5.1649).
    bizarre_rs_definition : {"brugada", "any_r_then_s"}, default "brugada"
        Which complex is an RS complex and where its interval starts (``rs_definition`` of
        oset.ecg.morphology.rs_interval). "brugada" (Brugada et al. 1991, doi:10.1161/01.CIR.83.5.1649): an R wave
        followed by an S wave and nothing else ('Complexes with QR, QRS, QS, monophasic R, or rSR morphology are
        not considered RS complexes'), from the onset of the R wave to the nadir of the S wave. "any_r_then_s": the
        behavior of OSET 5.0.0, any first positive wave followed by an S wave (qRS and rSR' counted), from the QRS
        onset. ValueError for another value.
    delta_confidence_step_pct : float, default 10.0
        Rounding step of delta_wave_confidence_pct (%; a probability exported in steps of 10 %).
    plateau_is_slur : bool, default True
        A plateau-topped R counts as notched or slurred (R_notched_or_slurred; R_broad_notched_slurred when it is
        also broad).

    Returns
    -------
    out : dict
        Always the same keys; per-lead entries over ``leads``: lists (None where not delineated) for the flags
        and labels, 1-D float arrays (NaN where not delineated) for the numbers.

        ``leads`` : tuple of str
        ``delta_wave``, ``broad_r``, ``broad_S``, ``monophasic_R``, ``prominent_R``, ``qrs_m_or_w_shape``,
        ``qrs_notched``, ``QRS_notch_after_R_peak``, ``R_notch``, ``R_notched_or_slurred``,
        ``R_broad_notched_slurred``, ``end_qrs_notch_or_slur``, ``epsilon_wave`` : list of bool or None
        ``qrs_notch`` : list of str or None
            "+", "-" or "none".
        ``J_wave_kind`` : list of str or None
            "notch", "slur" or "none".
        ``delta_wave_amp_uV`` (lead II only), ``delta_wave_polarity`` (+1, -1, or 0 for isoelectric initial
        forces, within ``polarity_iso_uV`` of ``delta_params``; II, III and aVF only),
        ``delta_wave_confidence_pct``, ``r_notch_count``, ``Jp_amp_uV``, ``end_qrs_notch_amp_uV`` :
        1-D float array
        ``delta_wave_frontal_axis_deg``, ``QRS_terminal_axis_deg`` : float
            deg (NaN missing).
        ``delta_wave_beats_count`` : float
            NaN without beats with QRS points.
        ``QRS_equiphasic``, ``tall_biphasic_RS_several_leads``, ``QRS_bizarre`` : bool or None
        ``qrs_transition`` : str or None
            The precordial transition (precordial_transition).
        ``waves`` : list
            Per lead: the QRS waves of qrs_wave_segments with their notches and slurs (``shape``), or None.

    Notes
    -----
    A lead without QRS points, whose average beat contains NaN, or for which a test cannot be applied gets None
    (flags, labels) or NaN (numbers): nothing is guessed. A lead with an isoelectric QRS (no wave) has no shape
    names. QRS_equiphasic needs all six limb leads, qrs_transition V1-V4, QRS_bizarre all six precordial leads;
    otherwise they are None. QRS_terminal_axis_deg uses the global QRS points, else the per-lead terminal levels
    of I and aVF; NaN without either. Only the delineator's own points are read (before the Bayesian fusion).

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    # Only the two onset readings of the delta test exist; an unknown one is an error, not a silent default.
    if delta_onset not in ("global", "lead"):
        raise ValueError(f"delta_onset: {delta_onset!r} is not 'global' or 'lead'")
    if bizarre_rs_definition not in ("brugada", "any_r_then_s"):
        raise ValueError(f"bizarre_rs_definition: {bizarre_rs_definition!r} is not 'brugada' or 'any_r_then_s'")
    # The view of the delineation (average beats, their points, the record points) and the QRS window of each lead
    v = DelineationView(delineation, fs)
    leads = qrs_leads(v, qrs_window)
    dp = {} if delta_params is None else dict(delta_params)
    lead_det = {}                 # {lead: {name: value}}

    # Delta wave: the common test on the average beat, from the global QRS onset (pre-excitation start)
    res = {}
    g_on = (v.detection_points if v.detection_points else {}).get("qrs_onset")
    use_global = delta_onset == "global" and is_number(g_on)
    for lead, x, on, off in leads:
        # The pre-excited activation starts at the global QRS onset (a lead's own onset can lie after its delta
        # wave); a global onset past the lead's offset is not this lead's QRS
        if use_global and g_on < off:
            on = float(g_on)
        r = morph(qrs_delta_wave, x, v.fs, on, off, dp)
        if r is None:
            continue                                  # the lead's beat contains NaN: not delineated
        res[lead] = r
        d = lead_det.setdefault(lead, {})
        if r["present"] is not None:
            d["delta_wave"] = r["present"]
        if lead == "II" and r["present"] is not None:
            d["delta_wave_amp_uV"] = float(r["amp_uV"]) if r["present"] else 0.0
        if lead in ("II", "III", "aVF") and r["polarity"] is not None:
            d["delta_wave_polarity"] = int(r["polarity"])
    # record names start missing (NaN or None) and are filled only where they can be measured
    rec = dict.fromkeys(RECORD_NAMES)
    for k in RECORD_NUMBERS:
        rec[k] = np.nan
    # delta axis from the signed delta levels of I and aVF (Fitzpatrick et al. 1994)
    if all(lead in res and is_number(res[lead]["amp_uV"]) for lead in ("I", "aVF")):
        ax = ecg_frontal_axis(res["I"]["amp_uV"], res["aVF"]["amp_uV"])
        if math.isfinite(ax):
            rec["delta_wave_frontal_axis_deg"] = ax
    # beat by beat: the count of pre-excited beats and, per lead, the share of beats with a delta wave
    flags = _beat_delta_flags(v, dp, beat_delta_pad_ms)
    if flags is not None:
        rec["delta_wave_beats_count"] = float(np.sum(flags.sum(axis=1) >= int(beat_delta_min_leads)))
        step = float(delta_confidence_step_pct)
        for i, lead in enumerate(v.leads):
            pct = PERCENT * float(np.mean(flags[:, i]))
            lead_det.setdefault(lead, {})["delta_wave_confidence_pct"] = float(step * mround(pct / step))

    # QRS waves, notches, slurs: the deflections of each lead, then the notches and slurs inside each
    np_ = {} if notch_params is None else dict(notch_params)
    wp = {} if waves_params is None else dict(waves_params)
    rs, eq, terminal, rsi = {}, {}, {}, {}
    waves_out = {}
    for lead, x, on, off in leads:
        sw = morph(qrs_wave_segments, x, v.fs, on, off, wp)
        waves_out[lead] = sw
        if sw is None:
            continue                                  # the lead's beat contains NaN: not delineated
        waves, base = sw["waves"], sw["level"]
        d = lead_det.setdefault(lead, {})
        if not waves:
            continue                                  # an isoelectric QRS: shapes undecided, left out
        shapes = [morph(wave_notches, x, v.fs, w["start"], w["end"], w["sign"], base, np_) for w in waves]
        if any(s is None for s in shapes):
            continue                                  # the lead's beat contains NaN: not delineated
        for w, s in zip(waves, shapes):
            w["shape"] = s
        # R and S amplitudes: equiphasic test, precordial transition, RS interval (Brugada criteria)
        pos = [w for w in waves if w["sign"] > 0]
        neg = [w for w in waves if w["sign"] < 0]
        big_r = max(pos, key=lambda w: w["amp_uV"]) if pos else None
        r_amp, s_amp = _r_s(waves)
        rs[lead] = (r_amp, s_amp)
        if lead in PRECORDIAL:
            rsi[lead] = rs_interval(waves, on, v.fs, bizarre_rs_definition)
        # equiphasic: R and abs(S) nearly equal, abs(R - abs(S)) <= equiphasic_tol * (R + abs(S)) (s_amp <= 0)
        tot = r_amp - s_amp
        eq[lead] = tot > 0 and abs(r_amp + s_amp) <= equiphasic_tol * tot
        # wave widths and polarity: broad R (LBBB), broad S (RBBB: longer than R or than broad_s_ms), monophasic R
        d["broad_r"] = bool(big_r is not None and big_r["dur_ms"] >= broad_r_ms)
        r_dur = big_r["dur_ms"] if big_r else 0.0
        s_waves = [w for w in neg if w["name"].startswith("S") or w["name"] == "QS"]
        # (the comparison with the R wave applies only when the lead has an R wave: a QS complex, or an S wave
        # without R, is broad only when longer than broad_s_ms)
        d["broad_S"] = any((big_r is not None and w["dur_ms"] > r_dur) or w["dur_ms"] > broad_s_ms for w in s_waves)
        d["monophasic_R"] = len(pos) == 1 and not any(abs(w["amp_uV"]) >= monophasic_neg_uv for w in neg)
        d["prominent_R"] = bool(r_amp > 0 and r_amp > abs(s_amp))
        # notches and slurs: M (two positive peaks) or W shape; a positive-wave notch gives "+" before a negative one.
        # A notch is a reversal of the slope inside a wave, a local peak that does not cross the baseline, so it
        # counts as a peak: a notched R has the M shape
        pos_notch = [q for w in pos for q in w["shape"]["notches"]]
        neg_notch = [q for w in neg for q in w["shape"]["notches"]]
        pos_slur = [q for w in pos for q in w["shape"]["slurs"]]
        neg_slur = [q for w in neg for q in w["shape"]["slurs"]]
        d["qrs_m_or_w_shape"] = (len(pos) + len(pos_notch) >= 2) or (len(neg) + len(neg_notch) >= 2)
        d["qrs_notch"] = "+" if (pos_notch or pos_slur) else ("-" if (neg_notch or neg_slur) else "none")
        d["qrs_notched"] = bool(pos_notch or neg_notch or len(pos) >= 2)     # an R' (rSR') counts as notched
        # 'after the R peak' refers to the first R wave; an R' is itself a second peak after it (rSR')
        if pos:
            r1 = pos[0]
            after = [q for q in r1["shape"]["notches"] if q["index"] > r1["shape"]["peak"]]
            d["QRS_notch_after_R_peak"] = bool(after or len(pos) >= 2)
        else:
            d["QRS_notch_after_R_peak"] = False
        d["R_notch"] = bool(pos_notch)
        d["r_notch_count"] = len(pos_notch)
        # A notched, slurred or plateau-topped R (any width); the LBBB R is also broad
        ns = bool(big_r is not None and (big_r["shape"]["notches"] or big_r["shape"]["slurs"]
                                         or (plateau_is_slur and big_r["shape"]["plateau"] is not None)))
        d["R_notched_or_slurred"] = ns                        # any width
        d["R_broad_notched_slurred"] = d["broad_r"] and ns    # broad R only
        # per-lead terminal QRS level: the fallback of the terminal axis without global QRS points; the mean over the
        # last terminal_ms of the QRS (the whole QRS when shorter) against the QRS-onset sample
        k = mround(terminal_ms * v.fs / MS_PER_S)
        lo = max(mround(off) - k, mround(on))
        terminal[lead] = float(np.mean(x[lo:mround(off) + 1]) - x[mround(on)])
    # record names from the per-lead R and S amplitudes
    if all(lead in eq for lead in LIMB):
        rec["QRS_equiphasic"] = all(eq[lead] for lead in LIMB)
    if all(lead in rs for lead in TRANSITION_LEADS):
        # precordial_transition reads its inputs as V1, V2, ... by position: V1 up to the first missing lead
        pl = []
        for lead in PRECORDIAL:
            if lead not in rs:
                break
            pl.append(lead)
        rec["qrs_transition"] = precordial_transition([rs[lead][0] for lead in pl], [rs[lead][1] for lead in pl],
                                                      {"equiphasic_tol": transition_tol})
    # tall biphasic R/S: equiphasic leads with R + abs(S) of the Katz-Wachtel voltage
    if tall_rs_uv is not None and rs:
        n_tall = sum(1 for lead, (r, s) in rs.items() if eq.get(lead) and r - s >= tall_rs_uv)
        rec["tall_biphasic_RS_several_leads"] = n_tall >= tall_rs_min_leads
    rec["QRS_bizarre"] = _bizarre(rsi, bizarre_reading, bizarre_rs_interval_ms)
    ax = _terminal_axis(v, terminal_ms)
    if ax is not None:
        rec["QRS_terminal_axis_deg"] = ax
    elif "I" in terminal and "aVF" in terminal:
        a = ecg_frontal_axis(terminal["I"], terminal["aVF"])
        if math.isfinite(a):
            rec["QRS_terminal_axis_deg"] = a

    # End-QRS notch or slur (J wave) on the downslope of the terminal R wave; no terminal R: left out
    jp = {} if jwave_params is None else dict(jwave_params)
    for lead, x, on, off in leads:
        r = morph(terminal_qrs_notch_slur, x, v.fs, on, off, jp)
        if r is None or r["kind"] is None:
            continue
        lead_det.setdefault(lead, {}).update({"J_wave_kind": r["kind"], "Jp_amp_uV": float(r["jp_uV"]),
                                              "end_qrs_notch_or_slur": r["kind"] != "none",
                                              "end_qrs_notch_amp_uV": float(r["jo_uV"])})

    # Epsilon wave, V1-V3, from the QRS offset to the lead's T onset (else the detector's own search limit)
    ep = {} if epsilon_params is None else dict(epsilon_params)
    for lead, x, _on, off in leads:
        if lead not in EPSILON_LEADS:
            continue
        t_on = (v.avg_points.get(lead) if v.avg_points.get(lead) else {}).get("t_onset")
        r = morph(epsilon_wave_detect, x, v.fs, off, ep, st_end=t_on if is_number(t_on) else None)
        if r is not None and r["present"] is not None:
            lead_det.setdefault(lead, {})["epsilon_wave"] = r["present"]

    # Fixed key set: per-lead lists and arrays over the leads, None or NaN where not delineated
    out = {"leads": v.leads}
    for k in LEAD_FLAGS + LEAD_LABELS:
        out[k] = per_lead(v.leads, {lead: d[k] for lead, d in lead_det.items() if k in d})
    for k in LEAD_NUMBERS:
        out[k] = per_lead_float(v.leads, {lead: d[k] for lead, d in lead_det.items() if k in d})
    out.update(rec)
    out["waves"] = per_lead(v.leads, waves_out)
    return out
