"""
rhythm_analysis_12lead - Rhythm of a delineated 12-lead ECG: sinus origin, the rhythm label, AV conduction, RR
regularity, ventricular ectopy and runs, chaotic ventricular activity, paroxysmal onset, T-wave alternans and
blocked premature atrial beats.

It reads the atrial events and the type of atrial activity of atrial_activity_12lead and the beat classes of
beat_classify_12lead:

- sinus_origin: discrete P waves of one morphology before the dominant beats, upright in ``sinus_p_positive_leads``
  ('Normal P wave axis and morphology', 'positive in Lead II', Emory; ectopic atrial P waves 'are most easily seen
  when the P waves are negative in the inferior leads', Drezner et al. 2017). The P polarity is the net P area of
  the average beat when its P wave is time-locked, else of the mean QRS-T residual over the detected P waves.
- sinus_P_wave: the P wave of the average beat is not inverted or flat in aVF (flat: below ``flat_p_uv``).
- rhythm and sinus_rhythm: sinus origin with 1:1 conduction (or Mobitz / other conduction without dissociation);
  sinus arrhythmia when the PP range of consecutive conducted sinus P waves exceeds ``sinus_arrhythmia_pp_ms`` or
  ``sinus_arrhythmia_pp_pct`` of their mean ('Longest and shortest P-P intervals vary by > 0.16 seconds or 10%',
  Emory; ``sinus_arrhythmia_rule``); ectopic atrial rhythm; junctional escape rhythm (no P waves, regular narrow
  QRS); supraventricular tachycardia (narrow QRS above ``tachy_bpm`` without sinus P waves); ventricular tachycardia
  (wide dominant QRS above ``tachy_bpm`` without 1:1 conduction, '>=3 consecutive beats with a rate >100 b.p.m.
  originating from the ventricles', ESC 2022); atrial fibrillation and flutter from the atrial activity.
- av_conduction, AV_dissociation, AV_conduction_ratio, dropped_QRS, PR_before_drop, capture_beats,
  blocked_P_in_median: oset.ecg.rhythm.av_conduction_pattern on the P onsets and the QRS onsets of the beats that
  can be conducted (not ventricular, junctional, paced or fusion); with discrete P waves not conducted 1:1 and a
  regular atrial rhythm faster than the ventricles, on the marched P waves (those hidden in a QRS-T included).
  blocked_P_in_median: 2:1 conduction with the blocked P waves at a constant distance (within ``sync_tol_ms``) from
  the preceding QRS.
- PP_shortening_before_pause: a pause (a PP interval at least ``pause_pp_ratio`` times the median PP; Minnesota 'a
  fixed multiple of the normal interval, + 10%', read as twice the interval minus 10 %) preceded by two
  successively shorter PP intervals, or by one when only two PP intervals precede the pause.
- P_before_dominant: P waves before at least ``no_p_share`` of the dominant beats ('fewer than 15% of the QRS
  complexes are preceded by P waves', MEANS); P_coupled_to_QRS: a P wave before at least ``coupled_share`` of the
  dominant beats with a PR range within ``coupled_pr_range_ms``.
- RR_regular, RR_irregular, RR_clustered: the RR range against ``rr_irregular_tol_ms``; clustered = one cluster of
  RR intervals (split at gaps above ``rr_cluster_gap_ms``) or a repeating pattern (bigeminy, trigeminy); irregular
  = above the tolerance without such a pattern. The pattern test takes its parameters (``rr_cluster_gap_ms``,
  ``rr_max_clusters``, ``rr_pattern_min_rr``, ``rr_pattern_min_share``, ``rr_pattern_share``) from ``atrial['params']``
  (those of atrial_activity_12lead), or the defaults of atrial_activity_12lead when ``atrial`` carries no params;
  the clusters use this function's own ``rr_cluster_gap_ms`` (both 80 ms by default, as in ecg-diagnosis).
- PVC_morphology ("none", "unifocal", "multifocal"), V_run_morphology ("none", "monomorphic", "polymorphic",
  "torsades", "bidirectional": runs of at least ``v_run_min_beats`` ventricular beats; torsades when the QRS
  amplitude waxes and wanes by ``tdp_modulation`` and the main deflection turns sign; bidirectional when the frontal
  QRS axis alternates by at least ``bidirectional_axis_deg``), short_coupled_PVC ('A PVC that interrupts the T-wave
  of the preceding conducted beat', ESC 2022).
- chaotic_ventricular_activity / chaotic_deflections: False when most beats are of the dominant shape with a high
  template correlation; True when the deflections are irregular in morphology and timing above ``tachy_bpm``
  (ventricular fibrillation 'without discrete QRS complexes').
- paroxysmal_onset_or_termination: a run of at least three beats at ``psvt_rate_bpm`` or faster that starts or ends
  inside the record, the RR intervals outside it at least ``psvt_abrupt_ratio`` times the run's.
- T_wave_alternans: oset.ecg.features.t_wave_alternans_index on consecutive usable dominant beats; True when in a
  lead the alternans amplitude is at least ``twa_uv`` (47 uV, the abnormal modified-moving-average value of Verrier
  et al. 2011) with an alternating share of at least ``twa_share``.
- blocked_APC_count: the blocked (non-conducted) premature atrial beats, 'a premature P wave not followed by a QRS
  complex', counted on the pauses (an RR at least ``blocked_pause_ratio`` times the median after a dominant beat on
  time): a selected atrial event inside the pause that is premature and not conducted, or a hidden atrial wave in
  the T window of the beat before the pause (the QRS-T residual there at least ``blocked_residual_ratio`` times the
  other beats' and at least ``blocked_residual_min_uv``). Only with discrete P waves; low sensitivity: most
  blocked premature atrial beats are not found.

Thresholds that no cited source prints are marked as such in the parameters.

Revision History:
    2026: First release (ecg-diagnosis project, R90-R95: ecg_diagnosis/delineate/detections/rhythm.py and the
          blocked premature atrial beats of rhythm_atrial.py)
    2026: Moved to OSET from the ecg-diagnosis project
    2026: Sample slices clipped at sample 0 (a negative bound counted from the end of the record): the P areas,
          the aVF P amplitude, the torsades test and the frontal QRS axis
    2026: blocked_min_beats, p_residual_window_ms and min_p_events exposed as parameters (were module constants),
          defaults unchanged
    2026: Help text: the empirical defaults marked as such (the blocked_* limits); the
          premature RR ratio no longer cites a vendor manual
    2026: march_rr_stat ('median' default, or 'mean'): the RR statistic of the marched-P test (as
          atrial_activity_12lead); av.p_of_beat of the Python version is NaN for a beat without a conducting P
          wave (was -1), as here (OSET review)
    2026: The RR-pattern parameters default to atrial_activity_12lead's (RR_PATTERN_DEFAULTS) instead of literal
          fallbacks; their sources documented
    2026 (v5.1.0): The shape shares and cluster correlations of the chaotic-activity test are taken over the
          complete beats (an incomplete beat of the delineation, beat_labels -1, has no shape cluster); help:
          PP_shortening_before_pause needs one shortening when only two PP intervals precede the pause, as
          the code always did (the help said at least two)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

References:
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis, technical report (the Emory
    report), May 2016, unpublished: sinus rhythm and arrhythmia, PSVT, VF,
    hidden P waves.
    K. Zeppenfeld et al., 2022 ESC Guidelines for the management of patients with ventricular arrhythmias and the
    prevention of sudden cardiac death, Eur Heart J 2022;43:3997-4126. doi:10.1093/eurheartj/ehac262 (PVCs, VT, torsades, VF, T-wave alternans).
    J. A. Drezner et al., International criteria for electrocardiographic interpretation in athletes: consensus
    statement, Br J Sports Med 2017;51:704-731. doi:10.1136/bjsports-2016-097331 (ectopic atrial P waves).
    F. M. Kusumoto et al., 2018 ACC/AHA/HRS Guideline on the evaluation and management of patients with
    bradycardia and cardiac conduction delay, Circulation 2019;140:e382-e482. doi:10.1161/CIR.0000000000000628 (AV block, Table 3).
    R. L. Verrier et al., Microvolt T-wave alternans physiological basis, methods of measurement, and clinical
    utility: consensus guideline by International Society for Holter and Noninvasive Electrocardiology, J Am Coll
    Cardiol 2011;58:1309-1324.
    doi:10.1016/j.jacc.2011.06.029.
    The Minnesota Code Classification System for Electrocardiographic Findings, University of Minnesota School of
    Public Health, ECG Coding Center, 2003 (8-5-1, 8-5-2; the P wave 'inverted or flat in aVF').
    E. W. Hancock et al., AHA/ACCF/HRS recommendations for the standardization and interpretation of the
    electrocardiogram, part V: electrocardiogram changes associated with cardiac chamber hypertrophy, J Am Coll
    Cardiol 2009;53:992-1002. doi:10.1016/j.jacc.2008.12.015 (P-wave duration).
    Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series Electrocardiographs, DIR 80011564 Ver F,
    2016 ('fewer than 15% of the QRS complexes are preceded
    by P waves').
    GE Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C, 2019 (the 'synchronous blocked P wave
    identified in the median complex').

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import (
    MIN_SEGMENT_SAMPLES,
    MS_PER_S,
    DelineationView,
    atrial_state,
    rr_clusters,
    rr_patterned,
)
from oset.ecg.features.ecg_axis_angle import ecg_axis_angle
from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.features.t_wave_alternans_index import t_wave_alternans_index
from oset.ecg.rhythm.atrial_activity_12lead import RR_PATTERN_DEFAULTS
from oset.ecg.rhythm.av_conduction_pattern import av_conduction_pattern
from oset.ecg.rhythm.ecg_rate import ecg_rate
from oset.ecg.rhythm.rhythm_runs import rhythm_runs
from oset.ecg.rhythm.rr_interval_series import rr_interval_series

MS_PER_MIN = 60000.0        # ms per min
#: count: a pause and the PP intervals before it (Minnesota 8-5-2) need at least this many P waves
PP_PAUSE_MIN_P = 4
#: ms: shortest T window of the hidden atrial wave of a blocked premature beat
BLOCKED_MIN_WINDOW_MS = 60.0

V_CLASSES = ("ventricular_premature", "ventricular_interpolated", "ventricular_escape")
NOT_CONDUCTED = V_CLASSES + ("junctional_premature", "junctional_escape", "atrial_paced", "ventricular_paced",
                             "av_paced", "biventricular_paced", "fusion")
CONDUCTED_SUPRAVENTRICULAR = ("dominant", "aberrant", "atrial_premature")
#: the detections of the function (each always a key of the output)
DETECTIONS = ("rhythm", "sinus_origin", "sinus_rhythm", "sinus_P_wave", "av_conduction", "AV_dissociation",
              "AV_conduction_ratio", "P_before_dominant", "P_coupled_to_QRS", "blocked_P_in_median", "capture_beats",
              "dropped_QRS", "PR_before_drop", "PP_shortening_before_pause", "RR_clustered", "RR_irregular",
              "RR_regular", "paroxysmal_onset_or_termination", "PVC_morphology", "V_run_morphology",
              "short_coupled_PVC", "chaotic_deflections", "chaotic_ventricular_activity", "T_wave_alternans",
              "blocked_APC_count")
#: the detections that are counts (NaN when not supplied)
COUNTS = ("capture_beats", "blocked_APC_count")
#: leads of the net P areas of the output (p_polarity["areas"]; NaN when not measured)
P_AREA_LEADS = ("I", "II", "aVF")


def _p_polarity(v, a, p):
    """({lead: net P area (uV s)}, source) of the dominant P wave, the polarity test of the sinus origin.

    With a time-locked P wave (P points on the average beat) the area is the sum of the average beat's P wave from
    its onset level, in I, II and aVF (source "average beat"). Otherwise the P wave is not in the average beat, and
    the area is that of the QRS-T cancellation residual averaged over ``p_residual_window_ms`` from each detected P
    onset (source "residual"); the residual holds only the atrial leads, so lead I is derived by Einthoven's law as
    II - III. ({}, None) with fewer than ``min_p_events`` P waves or without lead II in the residual."""
    gp = v.detection_points
    out = {}
    # time-locked P wave: measured on the average beat
    if gp.get("p_onset") is not None and gp.get("p_offset") is not None:
        # clipped at the window start (a negative index counts from the end)
        on, off = max(mround(gp["p_onset"]), 0), max(mround(gp["p_offset"]) + 1, 0)
        for lead in ("I", "II", "aVF"):
            if lead in v.avg:
                s = np.asarray(v.avg[lead], float)[on:off]
                if s.size >= MIN_SEGMENT_SAMPLES:
                    out[lead] = float(np.sum(s - s[0])) / v.fs  # uV x samples to uV s
        return out, "average beat"
    # P waves not locked to the QRS (AV block, dissociation): the mean residual over the detected P waves
    merged = a.get("merged") if a.get("merged") is not None else []
    rows = [v.leads[i] for i in a.get("rows", [])]
    if len(merged) < p["min_p_events"] or "II" not in rows:
        return out, None
    y = a["info"]["filtered"]
    w = mround(p["p_residual_window_ms"] / MS_PER_S * v.fs)
    segs = [y[:, mround(o):mround(o) + w] for o, _, _ in merged if mround(o) + w <= y.shape[1] and mround(o) >= 0]
    if not segs:
        return out, None
    m = np.mean(np.stack(segs), axis=0)
    area = {lead: float(np.sum(m[rows.index(lead)])) / v.fs for lead in rows}  # uV s
    if "II" in area:
        out["II"] = area["II"]
    if "aVF" in area:
        out["aVF"] = area["aVF"]
    if "II" in area and "III" in area:
        out["I"] = area["II"] - area["III"]
    return out, "residual"


def _areas_out(pol):
    """The net P areas for the output: every lead of P_AREA_LEADS, NaN when not measured."""
    return {lead: float(pol[lead]) if lead in pol else np.nan for lead in P_AREA_LEADS}


def _p_amplitude_avf(v):
    """(largest positive, largest negative) P deflection in aVF of the average beat (uV, both >= 0, from the P onset
    level), for Minnesota's 'inverted or flat in aVF' test of the sinus P wave; None without aVF, P points or with a
    P wave shorter than ``MIN_SEGMENT_SAMPLES``."""
    gp = v.detection_points
    if "aVF" not in v.avg or gp.get("p_onset") is None or gp.get("p_offset") is None:
        return None
    s = np.asarray(v.avg["aVF"], float)[max(mround(gp["p_onset"]), 0):max(mround(gp["p_offset"]) + 1, 0)]
    if s.size < MIN_SEGMENT_SAMPLES:
        return None
    s = s - s[0]
    return float(s.max()), float(-s.min())


def _marched_p(v, a, rr, p):
    """P onsets of the marched atrial rhythm (the events on it and the positions where it puts a P wave hidden in a
    QRS-T, not those at the ends of the record), when it was accepted and its cycle is shorter than the
    ``march_rr_stat`` (median or mean) RR interval by more than ``pp_tol_pct`` (more P waves than QRS complexes);
    else None.

    In 2:1 or higher-grade block every other P wave falls in a QRS or T wave and is not detected; the march of
    atrial_rhythm_march extends the regular atrial cycle over those positions, so the AV relation sees them."""
    mr = a.get("march")
    if mr is None or not mr["accepted"] or rr.size == 0:
        return None
    # only an atrial rhythm faster than the ventricles has blocked P waves to restore (ventricular cycle: the
    # march_rr_stat of the RR intervals)
    rr_ref = float(np.mean(rr)) if p["march_rr_stat"] == "mean" else float(np.median(rr))
    if not mr["cycle_ms"] < (1.0 - p["pp_tol_pct"] / 100.0) * rr_ref:
        return None
    n = v.signals.shape[1]
    # as atrial_rhythm_march's edge_ms: no hidden P wave is inferred near the record ends
    edge = p["march_edge_ms"] * v.fs / MS_PER_S
    g, ev, hd = mr["grid"], mr["event"], mr["hidden"]
    keep = (ev >= 0) | (hd & (g >= edge) & (g < n - edge))
    return np.asarray(g[keep], float)


def _chaotic(labels, corr, rr, hr, p):
    """Chaotic ventricular activity (ventricular fibrillation): 'A chaotic rhythm with undulations that are irregular
    in timing and morphology, without discrete QRS complexes' (ESC 2022); 'Chaotic and irregular deflections of
    varying amplitude and contour', 'Heart Rate > 100 BPM' (Emory).

    The deflections the beat detector took for beats are irregular in morphology (no shape cluster holds
    ``chaotic_dominant_share`` of them and their median correlation with their cluster template is below
    ``chaotic_min_corr``) and in timing (RR range above ``rr_irregular_tol_ms``), at a rate above ``tachy_bpm``.
    False with fewer than ``chaotic_min_beats`` deflections or fewer than two RR intervals."""
    if labels.size < p["chaotic_min_beats"] or rr.size < 2:
        return False
    biggest = max(np.sum(labels == k) for k in np.unique(labels)) / labels.size
    return bool(biggest < p["chaotic_dominant_share"] and np.median(corr) < p["chaotic_min_corr"]
                and rr.max() - rr.min() > p["rr_irregular_tol_ms"] and hr > p["tachy_bpm"])


def _twisting(v, idx, on, off, p):
    """Torsades de pointes over the run of beats ``idx``: 'continually changing QRS complexes that appear to spiral
    around the baseline of the electrocardiogram (ECG) lead in a sinusoidal pattern' (ESC 2022).

    Read as: in at least one lead the peak-to-peak QRS amplitude waxes and wanes (largest at least
    ``tdp_modulation`` times the smallest, with the smallest or the largest strictly inside the run) and the sign of
    the largest deflection turns at least once (the complexes twist around the baseline). The QT condition of the
    definition ('in the context of QT prolongation') is left to the reader. False with fewer than ``tdp_min_beats``
    beats or a beat without QRS points."""
    if len(idx) < p["tdp_min_beats"]:
        return False
    # per lead: the QRS amplitude envelope and the polarity of each complex over the run
    for li in range(len(v.leads)):
        x = v.signals[li]
        amp, sgn = [], []
        for i in idx:
            if not (np.isfinite(on[i]) and np.isfinite(off[i])) or off[i] <= on[i]:
                return False
            # clipped at the record start (a filled QRS onset may lie before it); a QRS wholly before it is not
            # measured
            s = x[max(mround(on[i]), 0):max(mround(off[i]) + 1, 0)]
            if s.size == 0:
                return False
            s = s - s[0]
            amp.append(float(s.max() - s.min()))
            sgn.append(1 if s.max() >= -s.min() else -1)
        amp = np.asarray(amp)
        if amp.min() <= 0:
            continue
        # waxing and waning: an extreme inside the run (a monotonic growth or decay is not a spindle)
        k_min, k_max = int(np.argmin(amp)), int(np.argmax(amp))
        inner = 0 < k_min < amp.size - 1 or 0 < k_max < amp.size - 1
        if amp.max() >= p["tdp_modulation"] * amp.min() and inner and len(set(sgn)) == 2:
            return True
    return False


def _sinus_arrhythmia(pp, p):
    """Sinus arrhythmia on the PP intervals (ms) of consecutive conducted sinus P waves: 'Longest and shortest P-P
    intervals vary by > 0.16 seconds or 10%' (Emory). ``sinus_arrhythmia_rule`` "either": the range exceeds
    ``sinus_arrhythmia_pp_ms`` or ``sinus_arrhythmia_pp_pct`` of the mean PP (as printed); "both": it exceeds both
    (the reading under which Emory's sinus-rhythm print, 'varies by < 0.16sec or < 10%', is the complement)."""
    rng = float(pp.max() - pp.min())
    a = rng > p["sinus_arrhythmia_pp_ms"]
    b = rng > p["sinus_arrhythmia_pp_pct"] / 100.0 * float(pp.mean())
    return bool(a and b) if p["sinus_arrhythmia_rule"] == "both" else bool(a or b)


def _frontal_axis(v, on, off):
    """Frontal QRS axis (deg) of a beat: atan2 of the net QRS areas (from the QRS onset level) in aVF and I of the
    filtered signal, for the beat-to-beat axis alternation of bidirectional VT. None without I or aVF or QRS points, or
    when both net areas are zero."""
    if "I" not in v.leads or "aVF" not in v.leads or not (np.isfinite(on) and np.isfinite(off)) or off <= on:
        return None
    a = max(mround(on), 0)     # clipped at the record start: a negative index counts from the end
    b = max(mround(off) + 1, 0)
    if b <= a:
        return None
    s1 = v.lead("I")[a:b]
    s2 = v.lead("aVF")[a:b]
    # gain 1: the plain atan2(aVF, I) without the hexaxial gain of aVF, the reading bidirectional_axis_deg applies to
    ax = ecg_frontal_axis(np.sum(s1 - s1[0]), np.sum(s2 - s2[0]), augmented_gain=1.0)
    return None if np.isnan(ax) else ax


def _blocked_apc(v, a, cls, q):
    """blocked_APC_count: the blocked (non-conducted) premature atrial beats, 'a premature P wave not followed by a
    QRS complex', counted on the pauses of the record.

    A pause (an RR at least ``pause_ratio`` times the median) after a dominant beat that is itself on time (its own
    RR at least ``prev_ratio_min`` times the median; the pause after a conducted premature beat is that beat's own)
    counts when either
    - a selected atrial event inside the pause is premature (at most ``premature_pp_ratio`` median PP after the
      previous one) and no QRS onset follows within ``conduct_ms`` (visible blocked P wave), or
    - the T window of the beat before the pause holds a hidden atrial wave: the QRS-T cancellation residual there
      (largest RMS over the atrial leads) is at least ``residual_ratio`` times the median of the other beats'
      windows and at least ``residual_min_uv`` (the premature P wave falls on the T wave and is not detected).
    A pause whose atrial events come on time is AV block or a sinus pause and is not counted.

    0 unless the atrial activity is discrete P waves; None (not examined) with fewer than ``min_beats`` beats or
    without the QRS-T residual. Low sensitivity: most blocked premature atrial beats are not
    found."""
    nb = len(v.beats)
    if nb < q["min_beats"] or "residual" not in a:
        return None
    if a.get("activity") != "discrete_p":
        return 0
    fs = v.fs

    def n_of(ms):
        return mround(ms * fs / MS_PER_S)

    r = np.asarray([b["r_peak"] for b in v.beats], dtype=int)
    rr = rr_interval_series(r, fs)[0]
    med = float(np.median(rr))
    res = np.asarray(a["residual"], float)
    # residual energy in the T window after each beat (ending before the next QRS); NaN when the window is too short
    win = []
    for i in range(nb - 1):
        lo, hi = r[i] + n_of(q["t_from_ms"]), r[i] + n_of(min(q["t_to_ms"], rr[i] - q["t_before_next_ms"]))
        if hi - lo < n_of(BLOCKED_MIN_WINDOW_MS) or hi > res.shape[1]:
            win.append(np.nan)
            continue
        seg = res[:, lo:hi]
        seg = seg - np.median(seg, axis=1, keepdims=True)
        win.append(float(np.max(np.sqrt(np.mean(seg ** 2, axis=0)))))
    win = np.asarray(win)
    # the selected atrial events and the QRS onsets (the R peak when a beat has no QRS onset: the nearest ventricular
    # fiducial, within about half a QRS of the onset and far inside conduct_ms)
    po = np.asarray(sorted(o for o, _, _ in (a.get("merged") if a.get("merged") is not None else [])), float)
    pp = rr_interval_series(po, fs, kind="events")[0] if po.size >= 2 else np.asarray([])
    med_pp = float(np.median(pp)) if pp.size else None
    qon = np.asarray([b["points"].get("qrs_onset") if b["points"].get("qrs_onset") is not None else b["r_peak"]
                      for b in v.beats], float)
    count = 0
    # each pause after an on-time dominant beat: first a visible premature P wave, else a hidden one on the T wave
    for i in range(1, nb - 1):
        if rr[i] < q["pause_ratio"] * med or cls[i] != "dominant" or rr[i - 1] < q["prev_ratio_min"] * med:
            continue
        hit = None
        if med_pp is not None:
            inside = po[(po > r[i]) & (po < r[i + 1])]
            for o in inside:
                prev = po[po < o]
                if prev.size and (o - prev[-1]) * MS_PER_S / fs <= q["premature_pp_ratio"] * med_pp \
                        and not np.any((qon > o) & (qon <= o + n_of(q["conduct_ms"]))):
                    hit = "visible"
                    break
        # hidden wave: the T-window energy against the median of the other beats' T windows
        if hit is None and np.isfinite(win[i]):
            others = np.delete(win, i)
            base = float(np.nanmedian(others)) if np.isfinite(others).any() else np.nan
            if np.isfinite(base) and win[i] >= q["residual_ratio"] * base and win[i] >= q["residual_min_uv"]:
                hit = "hidden"
        if hit:
            count += 1
    return count


def rhythm_analysis_12lead(delineation, fs, *, atrial, beats, pr_range_ms=(80.0, 400.0), pr_tol_ms=20.0,
                           pp_tol_pct=10.0, rr_irregular_tol_ms=120.0, dissociation_range_ms=80.0, ratio_share=0.8,
                           sinus_p_positive_leads=("II",), sinus_arrhythmia_pp_pct=10.0,
                           sinus_arrhythmia_pp_ms=160.0, sinus_arrhythmia_rule="either", march_edge_ms=100.0,
                           march_rr_stat="median", tachy_bpm=100.0, wide_qrs_ms=120.0, flat_p_uv=25.0, sync_tol_ms=40.0,
                           pause_pp_ratio=1.8, no_p_share=0.15, coupled_share=0.9, coupled_pr_range_ms=40.0,
                           rr_cluster_gap_ms=80.0, chaotic_dominant_share=0.5, chaotic_min_corr=0.8,
                           chaotic_min_beats=5, tdp_min_beats=5, tdp_modulation=2.0, psvt_rate_bpm=140.0,
                           psvt_abrupt_ratio=1.25, bidirectional_axis_deg=90.0, twa_uv=47.0, twa_share=0.8,
                           twa_min_beats=8, capture_rr_ratio=0.9, pp_skip_ratio=1.5, v_run_min_beats=3,
                           blocked_pause_ratio=1.25, blocked_prev_ratio_min=0.85, blocked_t_from_ms=200.0,
                           blocked_t_to_ms=520.0, blocked_t_before_next_ms=160.0, blocked_residual_ratio=1.5,
                           blocked_residual_min_uv=40.0, blocked_premature_pp_ratio=0.8, blocked_conduct_ms=350.0,
                           blocked_min_beats=4, p_residual_window_ms=100.0, min_p_events=3):
    """Rhythm detections of a delineated 12-lead ECG.

    The rhythm is read from two event series: the atrial events (P onsets of atrial_activity_12lead, with its type
    of atrial activity: discrete P waves, flutter, fibrillation or none) and the ventricular beats (R peaks, QRS
    onsets and classes of beat_classify_12lead). The stages, in the order in which each needs the earlier ones:

    1. RR regularity: the range of the RR intervals against ``rr_irregular_tol_ms``, their clusters, and repeating
       patterns (bigeminy, trigeminy), which are organized rhythms and not irregular.
    2. AV relation: oset.ecg.rhythm.av_conduction_pattern pairs the P onsets with the QRS onsets of the beats that
       can be conducted (not ventricular, junctional, paced or fusion beats). When more P waves than QRS complexes
       sit on a regular atrial rhythm, it is judged again on the marched P waves, which include the P waves hidden
       in a QRS-T complex.
    3. Sinus origin: discrete P waves of one morphology before the dominant beats, with a positive net P area in
       ``sinus_p_positive_leads`` (a sinus P wave is upright in II; ectopic atrial P waves are negative in the
       inferior leads). The area is measured on the average beat when its P wave is time-locked to the QRS, else
       on the mean QRS-T residual over the detected P waves.
    4. Rhythm label, from the atrial activity, the QRS width, the rate, the AV relation and the sinus origin; for a
       sinus rhythm, the PP range of consecutive conducted sinus P waves separates sinus arrhythmia.
    5. PP shortening before a pause (Minnesota 8-5-2).
    6. Ventricular ectopy: PVC morphology from the QRS shape clusters, the longest run of ventricular beats
       (monomorphic, polymorphic, torsades, bidirectional), and short-coupled PVCs (QRS onset before the preceding
       T end).
    7. Organized or chaotic ventricular activity (ventricular fibrillation has no discrete QRS complexes).
    8. Paroxysmal onset or termination of a fast run.
    9. T-wave alternans on consecutive usable dominant beats.
    10. Blocked premature atrial beats, counted on the pauses after an on-time dominant beat.

    Every detection is None when its inputs are missing; the counts are NaN then.

    Parameters
    ----------
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead; its ECG must be in microvolts (uV): the
        absolute thresholds (``*_uv``, ``*_uV``) are in uV. A delineation built by hand must hold the
        beats (``r_peaks`` and the beats' points in ``named_points``): the average beats and their points are read
        only when it has beats.
    fs : float
        Sampling frequency (Hz).
    atrial : dict
        The result of oset.ecg.rhythm.atrial_activity_12lead on the same delineation.
    beats : dict
        The result of oset.ecg.beats.beat_classify_12lead on the same delineation; None: nothing is examined.
    pr_range_ms : tuple of float, default (80.0, 400.0)
        PR range of a conducting P wave (ms).
    pr_tol_ms : float, default 20.0
        Two PR intervals within this are equal (ms).
    pp_tol_pct : float, default 10.0
        Constant P rate tolerance (% of the mean PP).
    rr_irregular_tol_ms : float, default 120.0
        RR range above which the RR intervals are irregular (ms).
    dissociation_range_ms : float, default 80.0
        Last-P-to-R range above which atria and ventricles are dissociated (ms). Empirical (no record).
    ratio_share : float, default 0.8
        Share of the RR intervals with N P waves for an N:1 ratio (unitless). Empirical (no record).
    sinus_p_positive_leads : tuple of str, default ("II",)
        Leads where the sinus P wave is upright.
    sinus_arrhythmia_pp_pct, sinus_arrhythmia_pp_ms : float, default 10.0, 160.0
        PP range of sinus arrhythmia (% of the mean PP; ms).
    sinus_arrhythmia_rule : {"either", "both"}, default "either"
        Sinus arrhythmia when the PP range exceeds either limit (as printed) or both.
    march_edge_ms : float, default 100.0
        No hidden P wave is inferred this near the record ends (ms).
    march_rr_stat : {"median", "mean"}, default "median"
        RR statistic the marched atrial cycle must be shorter than by more than ``pp_tol_pct`` for the AV relation
        to be judged on the marched P waves (atrial_activity_12lead has a parameter of the same name for its
        'marched' evidence, and ``march_select_rr_stat``, default "mean", for its selection of the events on the
        march). Any other value raises ValueError.
    tachy_bpm : float, default 100.0
        Tachycardia rate (bpm).
    wide_qrs_ms : float, default 120.0
        Wide dominant QRS (ms).
    flat_p_uv : float, default 25.0
        A P wave in aVF smaller than this is flat (uV).
    sync_tol_ms : float, default 40.0
        Constant distance of the blocked P waves from the preceding QRS (ms). Empirical (no record).
    pause_pp_ratio : float, default 1.8
        A PP interval at least this many median PP is a pause (unitless).
    no_p_share : float, default 0.15
        P waves before at least this share of the dominant beats (unitless).
    coupled_share : float, default 0.9
        Share of the dominant beats with a coupled P wave (unitless). Empirical (no record).
    coupled_pr_range_ms : float, default 40.0
        PR range of coupled P waves (ms). Empirical (no record).
    rr_cluster_gap_ms : float, default 80.0
        RR intervals split into clusters at gaps above this (ms).
    chaotic_dominant_share, chaotic_min_corr : float, default 0.5, 0.8
        Organized ventricular activity: the dominant share of the beats and their median template correlation
        (unitless). Empirical (no record).
    chaotic_min_beats : int, default 5
        Fewest deflections for chaotic activity (count). Empirical (no record).
    tdp_min_beats : int, default 5
        Fewest beats of torsades (count). Empirical (no record).
    tdp_modulation : float, default 2.0
        Largest over smallest QRS amplitude of torsades (unitless). Empirical (no record).
    psvt_rate_bpm : float, default 140.0
        Rate of a paroxysmal run (bpm; Emory PSVT 140-250).
    psvt_abrupt_ratio : float, default 1.25
        RR intervals outside the run at least this many times the run's (unitless). Empirical (no record).
    bidirectional_axis_deg : float, default 90.0
        Beat-to-beat change of the frontal QRS axis of bidirectional VT (deg).
    twa_uv : float, default 47.0
        T-wave alternans amplitude (uV; Verrier et al. 2011).
    twa_share : float, default 0.8
        Alternating share of T-wave alternans (unitless). Empirical (no record).
    twa_min_beats : int, default 8
        Fewest usable dominant beats for T-wave alternans (count). Empirical (no record).
    capture_rr_ratio : float, default 0.9
        RR ratio below which a beat in dissociation is a capture beat (unitless): the premature RR ratio of
        beat_classify_12lead (``premature_ratio``). Empirical (no record).
    pp_skip_ratio : float, default 1.5
        A PP interval above this many median PP spans a skipped beat (unitless).
    v_run_min_beats : int, default 3
        Fewest ventricular beats of a run (count).
    blocked_pause_ratio : float, default 1.25
        A pause: an RR interval at least this many median RR (unitless). Empirical: chosen on PTB-XL against the GE 12SL
        statement of blocked premature atrial complexes (18 records), with records of premature atrial complexes, sinus
        arrhythmia, normal ECGs and Mobitz block as controls; the test finds 5 of the 18 records.
    blocked_prev_ratio_min : float, default 0.85
        The beat before the pause is on time: its own RR at least this many median RR (unitless). Empirical, chosen with
        blocked_pause_ratio.
    blocked_t_from_ms, blocked_t_to_ms : float, default 200.0, 520.0
        The T window of the beat before the pause: from t_from after its R peak to t_to (ms) ...
    blocked_t_before_next_ms : float, default 160.0
        ... and at least this before the next R peak (ms). Empirical, chosen with blocked_pause_ratio.
    blocked_residual_ratio : float, default 1.5
        A hidden atrial wave: the largest residual RMS in that window at least this many times the median of the other
        beats' (unitless). Empirical, chosen with blocked_pause_ratio.
    blocked_residual_min_uv : float, default 40.0
        ... and at least this (uV). Empirical, chosen with blocked_pause_ratio.
    blocked_premature_pp_ratio : float, default 0.8
        A visible blocked premature P wave comes at most this many median PP after the previous one (unitless).
        Empirical, chosen with blocked_pause_ratio.
    blocked_conduct_ms : float, default 350.0
        ... with no QRS onset within this after it (ms). Empirical, chosen with blocked_pause_ratio.
    blocked_min_beats : int, default 4
        Fewest beats for the blocked premature atrial beats; with fewer, ``blocked_APC_count`` is not examined
        (count). Four beats give three RR intervals, the fewest whose median is still a normal RR when one of them is
        the pause itself.
    p_residual_window_ms : float, default 100.0
        Length of the QRS-T residual averaged from each detected P onset for the net P areas when the P wave is not
        time-locked (ms): about one P-wave duration (a P wave of 120 ms or more is abnormal, Hancock et al. 2009),
        so that the area sums the P wave and little of the PR segment after it.
    min_p_events : int, default 3
        Fewest detected P waves for the mean residual P wave of the net P areas, and fewest conducted sinus P waves
        for the PP intervals of sinus arrhythmia (count): three give a mean P wave and two PP intervals.

    Returns
    -------
    out : dict
        Always the same keys; None for a missing flag or label, NaN for a missing count.

        ``examined`` : bool
            False with fewer than two beats or without beat classes.
        ``rhythm`` : str or None
            "sinus", "sinus_arrhythmia", "ectopic_atrial", "junctional_escape", "supraventricular_tachycardia",
            "ventricular_tachycardia", "atrial_fibrillation", "atrial_flutter" or "other".
        ``sinus_origin``, ``sinus_rhythm``, ``sinus_P_wave`` : bool or None
        ``av_conduction`` : str or None
            "one_to_one", "mobitz_I", "mobitz_II", "complete_block" or "other".
        ``AV_dissociation`` : bool or None
        ``AV_conduction_ratio`` : str or None
            "1:1", "2:1", "3:1" or "other".
        ``P_before_dominant``, ``P_coupled_to_QRS``, ``blocked_P_in_median`` : bool or None
        ``capture_beats`` : float
            Capture beats in AV dissociation (NaN when not supplied).
        ``dropped_QRS`` : bool or None
        ``PR_before_drop`` : str or None
            "increasing", "constant" or "none".
        ``PP_shortening_before_pause`` : bool or None
        ``RR_clustered``, ``RR_irregular``, ``RR_regular`` : bool or None
        ``paroxysmal_onset_or_termination`` : bool or None
        ``PVC_morphology`` : str or None
        ``V_run_morphology`` : str or None
        ``short_coupled_PVC`` : bool or None
            A PVC interrupts the T wave of the preceding conducted beat; False when that T wave is known to be
            absent; None when its T end is not delineated.
        ``chaotic_deflections``, ``chaotic_ventricular_activity`` : bool or None
        ``T_wave_alternans`` : bool or None
        ``blocked_APC_count`` : float
            Blocked premature atrial beats (NaN when not examined).
        ``av`` : dict or None
            The result of av_conduction_pattern.
        ``p_polarity`` : dict
            ``areas`` {lead: net P area (uV s)} of I, II and aVF (NaN when not measured) and ``source``
            ("average beat", "residual" or None).
        ``marched_p`` : bool
            The AV relation was judged on the marched P waves.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    p = {"pr_range_ms": pr_range_ms, "pr_tol_ms": pr_tol_ms, "pp_tol_pct": pp_tol_pct,
         "rr_irregular_tol_ms": rr_irregular_tol_ms, "sinus_p_positive_leads": tuple(sinus_p_positive_leads),
         "sinus_arrhythmia_pp_pct": sinus_arrhythmia_pp_pct, "sinus_arrhythmia_pp_ms": sinus_arrhythmia_pp_ms,
         "sinus_arrhythmia_rule": sinus_arrhythmia_rule, "march_edge_ms": march_edge_ms, "tachy_bpm": tachy_bpm,
         "chaotic_dominant_share": chaotic_dominant_share, "chaotic_min_corr": chaotic_min_corr,
         "chaotic_min_beats": chaotic_min_beats, "tdp_min_beats": tdp_min_beats, "tdp_modulation": tdp_modulation,
         "min_p_events": min_p_events, "p_residual_window_ms": p_residual_window_ms, "march_rr_stat": march_rr_stat}
    if sinus_arrhythmia_rule not in ("either", "both"):
        raise ValueError(f"sinus_arrhythmia_rule: {sinus_arrhythmia_rule!r} is not 'either' or 'both'")
    if march_rr_stat not in ("median", "mean"):
        raise ValueError(f"march_rr_stat: {march_rr_stat!r} is not 'median' or 'mean'")
    v = DelineationView(delineation, fs)
    # fixed output: every detection None (counts NaN) until a stage decides it
    det = dict.fromkeys(DETECTIONS)
    for k in COUNTS:
        det[k] = np.nan
    out = {"examined": False, **det, "av": None, "p_polarity": {"areas": _areas_out({}), "source": None},
           "marched_p": False}
    nb = len(v.beats)
    if nb < 2 or beats is None or len(beats.get("beat_class", ())) != nb:
        return out
    # inputs: the atrial events and evidence, the beat classes, RR intervals and the width of the dominant QRS
    a = atrial_state(atrial)
    ap = (atrial or {}).get("params") or {}
    cls = beats["beat_class"]
    activity = a.get("activity")
    merged = a.get("merged") if a.get("merged") is not None else []
    ev = a.get("evidence") if a.get("evidence") is not None else {}
    r = np.asarray([b["r_peak"] for b in v.beats], float)
    on = np.asarray(beats["qrs_onset"], float)
    off = np.asarray(beats["qrs_offset"], float)
    rr = rr_interval_series(r, v.fs)[0]
    dom = np.array([b["normal"] for b in v.beats], bool)
    hr = ecg_rate(float(np.mean(rr)))
    info = beats["info"]
    dom_qrs = info["dominant_qrs_ms"]
    wide = bool(np.isfinite(dom_qrs) and dom_qrs >= wide_qrs_ms)

    # RR regularity
    # a repeating pattern (bigeminy, trigeminy) is clustered and not irregular; the pattern test takes the
    # parameters of atrial_activity_12lead
    rng = float(rr.max() - rr.min()) if rr.size >= 2 else None
    if rng is not None:
        cl = rr_clusters(rr, rr_cluster_gap_ms)
        q = {k: ap.get(k, d) for k, d in RR_PATTERN_DEFAULTS.items()}  # atrial params, else their defaults
        patterned = rr_patterned(rr, q["rr_cluster_gap_ms"], q["rr_max_clusters"], q["rr_pattern_min_rr"],
                                 q["rr_pattern_min_share"], q["rr_pattern_share"])
        det["RR_clustered"] = bool(len(cl) == 1 or patterned)
        det["RR_regular"] = bool(rng <= rr_irregular_tol_ms)
        det["RR_irregular"] = bool(rng > rr_irregular_tol_ms and not patterned)

    # AV relation
    # only beats that can be conducted from the atria are paired with P waves; flutter waves get a conduction ratio
    # but no AV pattern (the AV detections below are made with discrete P waves only)
    po = np.asarray([o for o, _, _ in merged], float)
    eligible = np.array([c not in NOT_CONDUCTED for c in cls], bool)
    avc = None
    marched_p = False
    if activity in ("discrete_p", "flutter") and po.size >= 2 and np.all(np.isfinite(on)):
        kw = {"pr_range_ms": pr_range_ms, "pr_tol_ms": pr_tol_ms, "pp_tol_pct": pp_tol_pct,
              "rr_tol_ms": rr_irregular_tol_ms, "dissociation_range_ms": dissociation_range_ms,
              "ratio_share": ratio_share}
        avc = av_conduction_pattern(po, on, v.fs, eligible,
                                    pp_constant=bool(ev.get("pp_constant") or ev.get("repeating")), **kw)
        pm = _marched_p(v, a, rr, p)
        if activity == "discrete_p" and avc["pattern"] != "one_to_one" and pm is not None:
            # more P waves than QRS complexes on a regular atrial rhythm: the AV relation is judged on the marched
            # P waves (those on the rhythm, and those hidden in a QRS-T where the rhythm puts them)
            po = pm
            marched_p = True
            avc = av_conduction_pattern(po, on, v.fs, eligible, pp_constant=True, **kw)
        # in flutter only the ratio is read: 'AV conduction ratio (ratio of flutter waves to QRS complexes) is usually
        # fixed and an even number' (Emory report); the PR-based patterns below need discrete P waves (a flutter
        # wave has no PR)
        if avc["ratio"] is not None:
            det["AV_conduction_ratio"] = avc["ratio"]
    if avc is not None and activity == "discrete_p":
        if avc["pattern"] is not None:
            det["av_conduction"] = avc["pattern"]
        if avc["dissociation"] is not None:
            det["AV_dissociation"] = avc["dissociation"]
            if avc["dissociation"]:
                # capture beats: premature supraventricular beats with a P wave during AV dissociation
                ratio = info["rr_ratio"]
                has_p = info["has_p"]
                det["capture_beats"] = float(sum(1 for i in range(1, nb) if np.isfinite(ratio[i])
                                                 and ratio[i] < capture_rr_ratio and has_p[i]
                                                 and cls[i] in CONDUCTED_SUPRAVENTRICULAR))
            else:
                det["capture_beats"] = 0.0
        # a dropped QRS: a blocked P wave that came on time (a blocked premature P wave is not AV block)
        det["dropped_QRS"] = bool(any(avc["blocked_on_time"][avc["blocked_p"].index(j)] for _, _, j in avc["drops"]))
        if avc["pr_before_drop"] is not None:
            det["PR_before_drop"] = avc["pr_before_drop"]
        if avc["ratio"] == "1:1":
            det["blocked_P_in_median"] = False
        elif avc["ratio"] == "2:1" and avc["blocked_p"]:
            # GE's 'synchronous blocked P wave in the median complex': the blocked P waves at a constant distance
            # from the preceding QRS onset
            d = []
            for j in avc["blocked_p"]:
                k = int(np.searchsorted(on, po[j])) - 1
                if k >= 0:
                    d.append((po[j] - on[k]) * MS_PER_S / v.fs)
            det["blocked_P_in_median"] = bool(len(d) >= 2 and max(d) - min(d) <= sync_tol_ms)
    elif activity in ("fibrillation", "flutter", "none"):
        # no discrete P waves: no P wave can be blocked
        det["dropped_QRS"] = False
        det["blocked_P_in_median"] = False

    # P waves and the dominant beats
    # MEANS: 'fewer than 15% of the QRS complexes are preceded by P waves' is no P before the dominant beats
    has_p = info["has_p"]
    if activity is not None and dom.any():
        share = float(np.mean(has_p[dom]))
        det["P_before_dominant"] = bool(share >= no_p_share) if activity == "discrete_p" else False
        prd = np.asarray(beats["pr_ms"], float)[dom & has_p]
        det["P_coupled_to_QRS"] = bool(activity == "discrete_p" and share >= coupled_share and prd.size >= 2
                                       and prd.max() - prd.min() <= coupled_pr_range_ms)
    # sinus origin: upright P waves of one morphology (consistent, time-locked or repeating at a fixed rate)
    pol, how = _p_polarity(v, a, p)
    sinus_origin = None
    if activity in ("fibrillation", "flutter", "none"):
        sinus_origin = False
    elif activity == "discrete_p" and all(lead in pol for lead in p["sinus_p_positive_leads"]):
        upright = all(pol[lead] > 0 for lead in p["sinus_p_positive_leads"])
        consistent = ev.get("consistent") or ev.get("locked") or ev.get("repeating")
        sinus_origin = bool(upright and consistent)
    det["sinus_origin"] = sinus_origin
    # Minnesota sinus P wave: not inverted (negative deflection the larger) or flat (below flat_p_uv) in aVF
    amp = _p_amplitude_avf(v)
    if activity in ("fibrillation", "flutter", "none"):
        det["sinus_P_wave"] = False
    elif activity == "discrete_p" and amp is not None:
        det["sinus_P_wave"] = bool(amp[0] >= flat_p_uv and amp[0] >= amp[1])

    # Rhythm label
    # order: the atrial activity decides AF and flutter; a fast wide-QRS rhythm without 1:1 conduction is VT
    # (ventricular origin, independent of the atria); then sinus or ectopic atrial origin of the P waves; without P
    # waves a regular narrow QRS is junctional escape, or SVT above tachy_bpm
    conducted_1to1 = avc is not None and avc["pattern"] == "one_to_one"
    rhythm = None
    if activity == "fibrillation":
        rhythm = "atrial_fibrillation"
    elif activity == "flutter":
        rhythm = "atrial_flutter"
    elif wide and hr > tachy_bpm and not conducted_1to1 and activity is not None:
        rhythm = "ventricular_tachycardia"
    elif activity == "discrete_p" and sinus_origin is not None:
        # sinus rhythm: sinus P waves conducted 1:1, or with second-degree block without dissociation
        if sinus_origin and avc is not None and not avc["dissociation"] and \
                avc["pattern"] in ("one_to_one", "mobitz_I", "mobitz_II", "other"):
            # the conducting P wave of each dominant beat (p_of_beat is NaN for a beat without one)
            spo = [po[int(avc["p_of_beat"][i])] for i in range(nb)
                   if np.isfinite(avc["p_of_beat"][i]) and cls[i] == "dominant"]
            pp = rr_interval_series(spo, v.fs, kind="events")[0] if len(spo) >= min_p_events else np.zeros(0)
            # only consecutive conducted sinus P waves (an interval spanning a skipped beat is not a PP interval)
            pp = pp[pp < pp_skip_ratio * np.median(pp)] if pp.size else pp
            rhythm = "sinus_arrhythmia" if pp.size >= 2 and _sinus_arrhythmia(pp, p) else "sinus"
        elif sinus_origin:
            rhythm = "other"            # sinus P waves with complete block or dissociation
        elif not wide and hr > tachy_bpm:
            rhythm = "supraventricular_tachycardia"
        else:
            rhythm = "ectopic_atrial"
    elif activity == "none":
        if not wide and det.get("RR_regular"):
            rhythm = "supraventricular_tachycardia" if hr > tachy_bpm else "junctional_escape"
        else:
            rhythm = "other"
    if rhythm is not None:
        det["rhythm"] = rhythm
        det["sinus_rhythm"] = rhythm in ("sinus", "sinus_arrhythmia")

    # PP shortening before a pause (Minnesota 8-5-2)
    # 'preceded by progressive shortening of P-P intervals': a pause (pause_pp_ratio median PP: 'a fixed multiple
    # of the normal interval, + 10%', read as twice the interval minus 10 %) after two successively shorter PP
    if po.size >= PP_PAUSE_MIN_P:
        pp = rr_interval_series(po, v.fs, kind="events")[0]
        med = float(np.median(pp))
        res = False
        for k in np.flatnonzero(pp >= pause_pp_ratio * med):
            # two successive shortenings before the pause (one when k = 2)
            if k >= 2 and pp[k - 1] < pp[k - 2] and (k < 3 or pp[k - 2] < pp[k - 3]):
                res = True
        det["PP_shortening_before_pause"] = res
    elif activity in ("fibrillation", "flutter", "none"):
        det["PP_shortening_before_pause"] = False

    # Ventricular ectopy
    # ESC 2022: unifocal PVCs have one QRS morphology (one shape cluster), multifocal several
    labels = v.labels if v.labels.size == nb else np.zeros(nb, dtype=int)
    vb = [i for i, c in enumerate(cls) if c in ("ventricular_premature", "ventricular_interpolated")]
    det["PVC_morphology"] = "none" if not vb else ("unifocal" if len({int(labels[i]) for i in vb}) == 1
                                                    else "multifocal")
    # the longest run of ventricular beats: one shape is monomorphic; several are polymorphic, torsades when the
    # complexes twist around the baseline, bidirectional when two shapes alternate beat to beat with the frontal
    # axis turning by at least bidirectional_axis_deg
    vflag = [c in V_CLASSES for c in cls]
    vruns = [(int(s), int(n)) for s, n in zip(*rhythm_runs(vflag)) if n >= v_run_min_beats]
    if not vruns:
        det["V_run_morphology"] = "none"
    else:
        s, n = max(vruns, key=lambda t: t[1])
        idx = list(range(s, s + n))
        types = [int(labels[i]) for i in idx]
        kind = "monomorphic" if len(set(types)) == 1 else "polymorphic"
        if kind == "polymorphic" and _twisting(v, idx, on, off, p):
            kind = "torsades"
        if len(set(types)) == 2 and all(types[k] != types[k + 1] for k in range(n - 1)):
            ax = [_frontal_axis(v, on[i], off[i]) for i in idx]
            if all(x is not None for x in ax):
                # a separation at exactly bidirectional_axis_deg (90 deg) is a tie decided at 1 ulp
                d = [ecg_axis_angle(ax[k + 1], ax[k], kind="separation") for k in range(n - 1)]
                if min(d) >= bidirectional_axis_deg:
                    kind = "bidirectional"
        det["V_run_morphology"] = kind
    # short-coupled PVC: 'A PVC that interrupts the T-wave of the preceding conducted beat' (QRS onset before the
    # preceding T end); None when only PVCs without a preceding T end were seen
    if not vb:
        det["short_coupled_PVC"] = False
    else:
        flags = []
        for i in vb:
            if i == 0 or cls[i - 1] not in CONDUCTED_SUPRAVENTRICULAR:
                continue
            prev = v.beats[i - 1]["points"]
            # unknown when the T end is not delineated (no key) or the QRS onset is missing: a value not measured is
            # kept apart from one measured as False
            if "t_offset" not in prev or not np.isfinite(on[i]):
                flags.append(None)
                continue
            t_off = prev["t_offset"]
            flags.append(False if t_off is None else bool(on[i] < t_off))  # an absent T wave is not interrupted
        if any(f is True for f in flags):
            det["short_coupled_PVC"] = True
        elif (flags and all(f is False for f in flags)) or not flags:
            det["short_coupled_PVC"] = False

    # Organized ventricular activity
    # discrete QRS complexes of a dominant shape rule VF out; chaotic only when both morphology and timing are
    # irregular at a fast rate; neither (None) in between
    corr = v.cluster_corr if v.cluster_corr.size == nb else np.zeros(nb)
    # the shape shares and correlations are taken over the complete beats (an incomplete beat, label -1, has no
    # shape cluster and no correlation); the RR intervals and the rate are those of all the beats
    cmp = labels >= 0
    if cmp.any() and dom[cmp].mean() >= chaotic_dominant_share and np.median(corr[dom]) >= chaotic_min_corr:
        det["chaotic_ventricular_activity"] = False
        det["chaotic_deflections"] = False
    elif _chaotic(labels[cmp], corr[cmp], rr, hr, {**p, "rr_irregular_tol_ms": rr_irregular_tol_ms}):
        det["chaotic_ventricular_activity"] = True
        det["chaotic_deflections"] = True

    # Paroxysmal onset / termination
    # Emory PSVT: 'the beginning or end of the PSVT must be seen': a run at psvt_rate_bpm or faster whose
    # neighboring RR intervals are all psvt_abrupt_ratio times longer (an abrupt, not a gradual, rate change)
    fast = np.concatenate([[False], rr <= MS_PER_MIN / psvt_rate_bpm])
    found = False
    for s, n in zip(*rhythm_runs(fast)):
        s, n = int(s), int(n)
        if n < 2:                       # n fast RR intervals = n + 1 beats; a run of >= 3 beats needs >= 2 intervals
            continue
        run_rr = float(np.mean(rr[s - 1:s - 1 + n]))
        before = rr[:s - 1]
        after = rr[s - 1 + n:]
        if (before.size and np.min(before) >= psvt_abrupt_ratio * run_rr) or \
                (after.size and np.min(after) >= psvt_abrupt_ratio * run_rr):
            found = True
    det["paroxysmal_onset_or_termination"] = found

    # T-wave alternans
    # on consecutive usable dominant beats only; the 47 uV threshold is the abnormal modified-moving-average value
    # of Verrier et al. 2011
    pts = [b["points"] for b in v.beats]
    usable = np.array(beats["usable"], bool) & dom
    amp_l, share_l, nbt = t_wave_alternans_index(v.signals, v.fs, [q.get("qrs_onset") for q in pts],
                                                 [q.get("t_onset") for q in pts], [q.get("t_offset") for q in pts],
                                                 usable, min_beats=twa_min_beats)
    if nbt >= twa_min_beats:
        det["T_wave_alternans"] = bool(np.any((amp_l >= twa_uv) & (share_l >= twa_share)))

    # Blocked premature atrial beats
    q = {"min_beats": blocked_min_beats, "pause_ratio": blocked_pause_ratio, "prev_ratio_min": blocked_prev_ratio_min, "t_from_ms": blocked_t_from_ms,
         "t_to_ms": blocked_t_to_ms, "t_before_next_ms": blocked_t_before_next_ms,
         "residual_ratio": blocked_residual_ratio, "residual_min_uv": blocked_residual_min_uv,
         "premature_pp_ratio": blocked_premature_pp_ratio, "conduct_ms": blocked_conduct_ms}
    n_blocked = _blocked_apc(v, a, cls, q)
    det["blocked_APC_count"] = np.nan if n_blocked is None else float(n_blocked)
    out.update(det)
    out.update({"examined": True, "av": avc, "p_polarity": {"areas": _areas_out(pol), "source": how},
                "marched_p": marched_p})
    return out
