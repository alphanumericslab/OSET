"""
_features_12lead_detections - Private helpers of ecg_features_12lead: the 12-lead detectors run on the delineation,
the features passed through from them, and the features computed from the beats, their classes and the atrial
events (beat counts and runs, rhythm patterns, premature and escape beats, the R-on-T PVC), and from earlier ECGs
of the same patient (serial features).

    det = run_detectors(ecg, fs, lead_names, delineation, given, run)
    passthrough(f, det, leads)
    beat_features(f, rec, splits, avg, leads, by_lead, fs, qrs_notch_min_dip_uv, limits=None)
    serial_features(f, priors, pick, thresholds)

The detectors are oset.ecg.pacing.pacing_analysis_12lead, oset.sqi.sqi_ecg_12lead,
oset.ecg.rhythm.atrial_activity_12lead, oset.ecg.beats.beat_classify_12lead, oset.ecg.rhythm.rhythm_analysis_12lead
and oset.ecg.morphology.ecg_morphology_{p, qrs, st_t}_12lead, run in that order (each takes the outputs of the
earlier ones). A flag is 1.0 or 0.0, a label a str; a value that cannot be measured is NaN (None for a label).

Every feature is a measurement, not a diagnosis: counts, intervals (ms), rates (bpm) and flags read from the beat
series, the beat classes and the atrial events. A flag that combines several parts uses the three-valued (Kleene)
logic of `_any`: 1.0 when one part holds, 0.0 when every part is 0.0, NaN otherwise (none holds, some unknown). The
interval tolerances and pattern lengths (`limits` of beat_features, inputs of ecg_features_12lead) default to
RR_CONSISTENT_MS, PP_CONSISTENT_MS, PR_CONSTANT_MS, PATTERN_MAX_PERIOD and NOTCH_MIN_PEAKS: OSET defaults (choices,
not published thresholds), whose reasons are given at each constant and in the help of ecg_features_12lead; the
thresholds of the serial features and of the QRS notch dip have no default and are inputs of ecg_features_12lead.

Revision History:
    2026: First release (ecg-diagnosis project, the neutral measurement layer: ecg_diagnosis/neutral/extraction*.py
          and ecg_diagnosis/delineate/detections); moved to OSET
    2026: The rhythm tolerances and pattern lengths are inputs (`limits`; the module constants are their defaults,
          results unchanged) and are documented as OSET defaults; the citation of an unpublished report removed

Authors:
    Reza Sameni, 2026

References:
    Barold SS, Herweg B. Mobitz type II second-degree atrioventricular block: a commonly overdiagnosed and
    misinterpreted arrhythmia. Front Cardiovasc Med 2024;11:1450705. doi:10.3389/fcvm.2024.1450705 (related
    material for PR_CONSTANT_MS: constant PR intervals are defined without a numeric tolerance).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import itertools
import math

import numpy as np

from oset.ecg.features.ecg_reference_level import ecg_reference_level
from oset.ecg.features.ecg_wave_peaks import ecg_wave_peaks

NAN = float("nan")
MS_PER_S = 1000.0               # ms per s
MS_PER_MIN = 60000.0            # ms per minute: rate (bpm) = 60000 / interval (ms)
PCT = 100.0                     # percent per unit fraction
STANDARD_LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
RIGHT_PRECORDIAL = ("V1", "V2", "V3")
#: V1-V3 and their high positions (one and two intercostal spaces up): the leads of ST_morphology
BRUGADA_LEADS = RIGHT_PRECORDIAL + ("V1_ICS3", "V2_ICS3", "V3_ICS3", "V1_ICS2", "V2_ICS2", "V3_ICS2")
#: the detector outputs ecg_features_12lead reads, in the order they are run
DETECTORS = ("pacing", "quality", "atrial", "beats", "rhythm", "p_morphology", "qrs_morphology", "st_t_morphology")
#: the keys of a full ecg_delineate_12lead result that the detectors read (a reduced delineation cannot be examined)
DETECTOR_KEYS = ("ecg_filtered", "dominant", "beat_labels", "beat_lags", "cluster_corr")
FIBRILLATORY = ("fibrillation", "flutter")
PREMATURE = ("atrial_premature", "junctional_premature", "ventricular_premature", "ventricular_interpolated")
VPC = ("ventricular_premature", "ventricular_interpolated")
ESCAPE = ("junctional_escape", "ventricular_escape")
PACED_V = ("ventricular_paced", "av_paced", "biventricular_paced")
PACED_ANY = ("atrial_paced",) + PACED_V
NOT_OF_THE_RHYTHM = PREMATURE + ("unclassified",)
#: a beat class that a PVC can follow with its R peak on the T wave (a conducted beat)
R_ON_T_BEFORE = ("dominant", "aberrant", "atrial_premature")
PAIR = 2                        # count: a couplet; an RR interval with one conducted and one blocked atrial event
TEN_S = 10.0                    # s: the 10-s tracing of the "per 10 s" count
# OSET defaults of the rhythm tolerances and pattern lengths (inputs of ecg_features_12lead; no published source
# fixes these values for automated measurement; all are kept from the ecg-diagnosis code). R-R and P-P: teaching
# texts draw the line of sinus arrhythmia at a P-P variation of either 0.12 s or 0.16 s; the defaults use the two
# values, 120 ms for R-R and 160 ms for P-P.
RR_CONSISTENT_MS = 120.0        # ms: R-R intervals agree within this (OSET default; three small squares at 25 mm/s)
PP_CONSISTENT_MS = 160.0        # ms: P-P intervals agree within this (OSET default; four small squares at 25 mm/s)
PATTERN_MAX_PERIOD = 4          # beats: longest repeating pattern, up to quadrigeminy (OSET default)
PATTERN_MIN_CYCLES = 2          # cycles: a pattern is seen at least twice
# PR: the definitions of a constant PR interval give no numeric tolerance (Barold and Herweg 2024); 40 ms, one small
# square at 25 mm/s, absorbs the jitter of the per-beat P onsets and QRS onsets (OSET default).
PR_CONSTANT_MS = 40.0           # ms: per-beat PR intervals within this are constant (OSET default)
EDGE_BEAT_MIN_BEATS = 3         # count: the edge-beat P rule needs at least this many beats
NOTCH_MIN_PEAKS = 2             # count: peaks of one wave that make it notched (a notch splits a wave in two peaks)
#: the default `limits` of beat_features: R-R, P-P and PR tolerances (ms), longest pattern (beats), notch peaks
DEFAULT_LIMITS = {"rr_ms": RR_CONSISTENT_MS, "pp_ms": PP_CONSISTENT_MS, "pr_ms": PR_CONSTANT_MS,
                  "max_period": PATTERN_MAX_PERIOD, "notch_peaks": NOTCH_MIN_PEAKS}
#: (detector, key, type) of the global features passed through
GLOBAL_PASSTHROUGH = (
    ("atrial", "P_waves", "label"), ("atrial", "edge_beat_p_unobserved", "flag"),
    ("pacing", "RV_paced_rhythm", "flag"),
    ("p_morphology", "P_notch_interval_ms", "number"), ("p_morphology", "P_terminal_axis_deg", "number"),
    ("qrs_morphology", "QRS_equiphasic", "flag"), ("qrs_morphology", "tall_biphasic_RS_several_leads", "flag"),
    ("qrs_morphology", "QRS_bizarre", "flag"),
    ("st_t_morphology", "TU_fusion", "flag"), ("st_t_morphology", "U_prominent", "flag"),
    ("st_t_morphology", "secondary_STT_changes", "flag"),
    ("rhythm", "rhythm", "label"), ("rhythm", "sinus_origin", "flag"), ("rhythm", "av_conduction", "label"),
    ("rhythm", "AV_dissociation", "flag"), ("rhythm", "PVC_morphology", "label"),
    ("rhythm", "V_run_morphology", "label"), ("rhythm", "short_coupled_PVC", "flag"),
    ("rhythm", "chaotic_deflections", "flag"), ("rhythm", "chaotic_ventricular_activity", "flag"),
    ("rhythm", "paroxysmal_onset_or_termination", "flag"), ("rhythm", "T_wave_alternans", "flag"),
    ("rhythm", "blocked_APC_count", "number"))
#: (detector, key, type, leads: a tuple, or None for every lead of the detector) of the per-lead features
LEAD_PASSTHROUGH = (
    ("qrs_morphology", "delta_wave", "flag", STANDARD_LEADS),
    ("qrs_morphology", "prominent_R", "flag", STANDARD_LEADS),
    ("qrs_morphology", "broad_S", "flag", STANDARD_LEADS), ("qrs_morphology", "monophasic_R", "flag", STANDARD_LEADS),
    ("qrs_morphology", "R_broad_notched_slurred", "flag", None),
    ("qrs_morphology", "epsilon_wave", "flag", RIGHT_PRECORDIAL),
    ("qrs_morphology", "J_wave_kind", "label", STANDARD_LEADS),
    ("qrs_morphology", "Jp_amp_uV", "number", STANDARD_LEADS),
    ("st_t_morphology", "ST_shape", "label", None), ("st_t_morphology", "ST_morphology", "label", BRUGADA_LEADS),
    ("st_t_morphology", "ST_after_J_shape", "label", STANDARD_LEADS),
    ("st_t_morphology", "ST_convex", "flag", STANDARD_LEADS), ("st_t_morphology", "T_biphasic", "flag", STANDARD_LEADS),
    ("st_t_morphology", "T_notched", "flag", STANDARD_LEADS),
    ("st_t_morphology", "T_prominent", "flag", STANDARD_LEADS),
    ("st_t_morphology", "T_symmetrical", "flag", STANDARD_LEADS))
#: the earlier-ECG features: lead sets and the threshold names
STJ_PRIOR_LEADS = ("V2", "V3")
PICKS = ("earliest", "latest")


def run_detectors(ecg, fs, lead_names, delineation, given, run):
    """The detector outputs ({name: output} over DETECTORS): those `given`, and the others run here when `run` is
    True and their inputs are at hand (the recorded ECG for pacing, quality and beats; a full delineation)."""
    # Detector outputs given by the caller are used as they are; the others are run here when possible.
    out = dict(given or {})
    unknown = sorted(set(out) - set(DETECTORS))
    if unknown:
        raise ValueError(f"detections: unknown keys {unknown}; known: {list(DETECTORS)}")
    if not run or any(k not in delineation for k in DETECTOR_KEYS):
        return out  # a reduced delineation cannot be examined: only the given outputs
    from oset.ecg.beats.beat_classify_12lead import beat_classify_12lead
    from oset.ecg.morphology.ecg_morphology_p_12lead import ecg_morphology_p_12lead
    from oset.ecg.morphology.ecg_morphology_qrs_12lead import ecg_morphology_qrs_12lead
    from oset.ecg.morphology.ecg_morphology_st_t_12lead import ecg_morphology_st_t_12lead
    from oset.ecg.pacing.pacing_analysis_12lead import pacing_analysis_12lead
    from oset.ecg.rhythm.atrial_activity_12lead import atrial_activity_12lead
    from oset.ecg.rhythm.rhythm_analysis_12lead import rhythm_analysis_12lead
    from oset.sqi.sqi_ecg_12lead import sqi_ecg_12lead
    d = delineation
    # The chain of the detectors: pacing, quality, atrial activity, beat classes, rhythm; then the morphology.
    if ecg is not None and "pacing" not in out:
        out["pacing"] = pacing_analysis_12lead(ecg, fs, d, lead_names)
    if ecg is not None and "quality" not in out:
        out["quality"] = sqi_ecg_12lead(ecg, fs, d, lead_names, pacing=out.get("pacing"))
    if "atrial" not in out:
        out["atrial"] = atrial_activity_12lead(d, fs, pacing=out.get("pacing"))
    if ecg is not None and "beats" not in out:
        out["beats"] = beat_classify_12lead(ecg, fs, d, lead_names, atrial=out["atrial"], pacing=out.get("pacing"),
                                            quality=out.get("quality"))
    if "rhythm" not in out and "beats" in out:
        out["rhythm"] = rhythm_analysis_12lead(d, fs, atrial=out["atrial"], beats=out["beats"])
    for key, fn in (("p_morphology", ecg_morphology_p_12lead), ("qrs_morphology", ecg_morphology_qrs_12lead),
                    ("st_t_morphology", ecg_morphology_st_t_12lead)):
        if key not in out:
            out[key] = fn(d, fs)
    return out


def _flag(v):
    """1.0, 0.0, or NaN (None or NaN)."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return NAN
    return 1.0 if bool(v) else 0.0


def _number(v):
    """A float, or NaN for None."""
    return NAN if v is None else float(v)


def _label(v):
    """A str, or None for None or NaN."""
    return None if v is None or (isinstance(v, float) and math.isnan(v)) else str(v)


CAST = {"flag": _flag, "number": _number, "label": _label}
MISSING_OF = {"flag": NAN, "number": NAN, "label": None}


def passthrough(f, det, leads):
    """The features read from the detector outputs `det`; a detector not run gives NaN (None for a label)."""
    # Global features: one value per record; per-lead features: one value per lead of the lead set, keyed
    # "name[lead]".
    for name, key, kind in GLOBAL_PASSTHROUGH:
        out = det.get(name)
        f[key] = CAST[kind](out.get(key)) if out is not None else MISSING_OF[kind]
    for name, key, kind, lead_set in LEAD_PASSTHROUGH:
        out = det.get(name)
        by_lead = {}
        if out is not None:
            by_lead = dict(zip([str(ld) for ld in out["leads"]], list(out[key])))
        for ld in leads:
            if lead_set is not None and ld not in lead_set:
                continue
            v = by_lead.get(ld)
            f[f"{key}[{ld}]"] = CAST[kind](v) if v is not None else MISSING_OF[kind]


def _is_num(v):
    """True for a measured value: neither None (absent) nor NaN (not delineated)."""
    return v is not None and not (isinstance(v, float) and math.isnan(v))


def _beat_intervals(fs, starts, ends):
    """(index, ms) of end - start for every beat with both points; None (not measured) when no beat has both and
    some point is not delineated (NaN) while none is absent (None)."""
    pairs, n_absent, n_missing = [], 0, 0
    for i, (a, b) in enumerate(zip(starts, ends)):
        if _nm(a) or _nm(b):
            n_missing += 1
        elif a is None or b is None:
            n_absent += 1
        else:
            pairs.append((i, (b - a) * MS_PER_S / fs))
    if not pairs and n_missing and not n_absent:
        return None
    return pairs


def _nm(v):
    """True for NaN: a point that is not delineated (not measured), as opposed to None (absent)."""
    return isinstance(v, float) and math.isnan(v)


def _median(values):
    """Median of a non-empty list: the middle value, or the mean of the two middle values for an even count."""
    s = sorted(values)
    k = len(s) // 2
    return s[k] if len(s) % 2 else (s[k - 1] + s[k]) / 2.0


def _p_per_rr(p_times, r):
    """(index, count) for every beat after the first: the atrial events after the previous R peak, up to this one."""
    return [(i, sum(1 for p in p_times if r[i - 1] < p <= r[i])) for i in range(1, len(r))]


def _rate(interval_ms):
    """Rate (bpm) of a mean interval (ms); NaN for a non-positive interval."""
    return MS_PER_MIN / interval_ms if interval_ms > 0 else NAN


def _count(classes, *wanted):
    """Number of beats of the `wanted` classes; NaN without classes."""
    return NAN if classes is None else float(sum(1 for c in classes if c in wanted))


def _runs(flags):
    """(start, length) of every run of consecutive True flags (rhythm_runs, kind "flags")."""
    from oset.ecg.rhythm.rhythm_runs import rhythm_runs
    starts, lengths = rhythm_runs(flags, kind="flags")
    return [(int(s), int(n)) for s, n in zip(starts, lengths)]


def _repeating_cycles(flags, period):
    """Total number of cycles in the stretches where every `period`-th beat is flagged (2: bigeminy, 3: trigeminy),
    from rhythm_runs (kind "repeating")."""
    from oset.ecg.rhythm.rhythm_runs import rhythm_runs
    _, cycles = rhythm_runs(flags, kind="repeating", period=period)
    return float(np.sum(cycles))


def beat_features(f, rec, splits, avg, leads, by_lead, fs, qrs_notch_min_dip_uv, limits=None):
    """The features of the beat series, the beat classes and the atrial events (`rec`: "r" R peaks, "points" the
    beats' points, "classes", "normal", "p_waves", "activity", "n_samples", "global" the global points of the average
    beat; `limits`: the tolerances and pattern lengths, keys of DEFAULT_LIMITS, a missing key taking its default)."""
    lim = {**DEFAULT_LIMITS, **(limits or {})}
    r, pts, classes, p_waves = rec["r"], rec["points"], rec["classes"], rec["p_waves"]
    nb = len(r)

    def bp(name):
        """The point `name` of every beat (NaN where the beat lacks it)."""
        return [p.get(name, NAN) for p in pts]

    per_rr = _p_per_rr(sorted(p_waves), r) if p_waves is not None and nb else None
    pr = _beat_intervals(fs, bp("p_onset"), bp("qrs_onset"))
    # The atrial events per RR interval; the per-beat PR intervals.
    f["PR_beats_median_ms"] = NAN if not pr else _median([v for _, v in pr])
    f["PR_beats_range_ms"] = NAN if not pr else max(v for _, v in pr) - min(v for _, v in pr)
    _pr_at_block(f, per_rr, pr)
    f["P_to_R_range_ms"] = _p_to_r_range(r, p_waves, fs, None)
    keep = None if classes is None else (lambda i: classes[i] not in ESCAPE)
    f["P_to_R_conducted_range_ms"] = _p_to_r_range(r, p_waves, fs, keep)
    # Beat classes: counts, percentages, runs of ventricular premature beats.
    f["APC_count"] = _count(classes, "atrial_premature")
    f["JPC_count"] = _count(classes, "junctional_premature")
    f["VPC_count"] = _count(classes, *VPC)
    dur_s = rec["n_samples"] / fs if rec["n_samples"] else NAN
    f["VPC_per_10s_count"] = f["VPC_count"] * TEN_S / dur_s if np.isfinite(f["VPC_count"]) else NAN
    f["non_premature_QRS_rate_bpm"] = _non_premature_rate(r, classes, fs)
    f["junctional_escape_count"] = _count(classes, "junctional_escape")
    f["ventricular_escape_count"] = _count(classes, "ventricular_escape")
    f["ventricular_paced_pct"] = _pct(classes, PACED_V)
    f["paced_pct"] = _pct(classes, PACED_ANY)
    _vpc_runs(f, r, classes, fs)
    _rp(f, r, p_waves, fs)
    # Patterns of the rhythm.
    _patterns(f, rec, bp, pr, per_rr, fs, lim)
    f["QRS_notched"] = _qrs_notched(splits, avg, leads, by_lead, fs, qrs_notch_min_dip_uv, lim["notch_peaks"])
    _premature_escape(f, rec, bp, fs)
    f["short_coupled_PVC_R_on_T"] = _r_on_t(rec, bp)


def _pr_at_block(f, per_rr, pr):
    """PR change and shortening around the RR intervals holding one blocked atrial event (two events)."""
    keys = ("PR_change_at_block_ms", "PR_shortening_at_block_ms")
    if per_rr is None or pr is None:
        f[keys[0]] = f[keys[1]] = NAN
        return
    # A blocked atrial event leaves two events in one RR interval; compare the PR of the conducted beat before the
    # block with that of the beat after it (in Wenckebach periodicity the PR shortens after the dropped QRS).
    by_beat = dict(pr)
    blocked = [i for i, k in per_rr if k == PAIR]
    pairs = [(by_beat[i - 1], by_beat[i]) for i in blocked if i in by_beat and (i - 1) in by_beat]
    if not blocked or not pairs:
        f[keys[0]] = f[keys[1]] = NAN
        return
    f[keys[0]] = max(abs(a - b) for b, a in pairs)
    f[keys[1]] = min(b - a for b, a in pairs)


def _p_to_r_range(r, p_waves, fs, keep):
    """Range over the beats (those `keep` admits) of the time from the latest atrial event before the R peak."""
    if p_waves is None:
        return NAN
    ps = sorted(p_waves)
    vals = []
    for i, rp in enumerate(r):
        if keep is not None and not keep(i):
            continue
        before = [p for p in ps if p < rp]
        if before:
            vals.append((rp - before[-1]) * MS_PER_S / fs)
    return max(vals) - min(vals) if len(vals) >= PAIR else NAN


def _non_premature_rate(r, classes, fs):
    """60000 x (k - 1) / the span of the k classified beats that are not premature (the underlying rhythm)."""
    if classes is None:
        return NAN
    keep = [p for p, c in zip(r, classes) if c not in NOT_OF_THE_RHYTHM]
    if len(keep) < PAIR:
        return NAN
    return _rate((keep[-1] - keep[0]) * MS_PER_S / fs / (len(keep) - 1))


def _pct(classes, wanted):
    """Percentage of the beats of the `wanted` classes; NaN without classes."""
    if not classes:
        return NAN
    return PCT * sum(1 for c in classes if c in wanted) / len(classes)


def _vpc_runs(f, r, classes, fs):
    """Couplets, the longest run, its rate and duration, bigeminy and trigeminy cycles of the VPCs."""
    keys = ("VPC_pairs_count", "VPC_longest_run_count", "VPC_run_rate_bpm", "VPC_run_duration_s",
            "VPC_bigeminy_cycles_count", "VPC_trigeminy_cycles_count")
    if classes is None:
        for k in keys:
            f[k] = NAN
        return
    # Runs of consecutive VPCs: couplets are runs of two; the rate is that of the mean RR interval inside the longest
    # run.
    flags = [c in VPC for c in classes]
    runs = _runs(flags)
    f["VPC_pairs_count"] = float(sum(1 for _, n in runs if n == PAIR))
    start, n = max(runs, key=lambda sn: sn[1]) if runs else (None, 0)
    f["VPC_longest_run_count"] = float(n)
    if n < PAIR:
        f["VPC_run_rate_bpm"] = f["VPC_run_duration_s"] = NAN
    else:
        rr = np.diff(np.asarray(r[start:start + n], dtype=float)) * MS_PER_S / fs
        f["VPC_run_rate_bpm"] = _rate(float(sum(rr) / len(rr)))
        f["VPC_run_duration_s"] = (r[start + n - 1] - r[start]) / fs
    f["VPC_bigeminy_cycles_count"] = _repeating_cycles(flags, 2)
    f["VPC_trigeminy_cycles_count"] = _repeating_cycles(flags, 3)


def _rp(f, r, p_waves, fs):
    """Median R-to-atrial-event and atrial-event-to-next-R times over the RR intervals with one atrial event."""
    if p_waves is None or not len(r):
        f["RP_interval_ms"] = f["P_to_next_R_ms"] = NAN
        return
    ps = sorted(float(v) for v in p_waves)
    pairs = []
    for a, b in itertools.pairwise(r):
        inside = [v for v in ps if a < v < b]
        if len(inside) == 1:
            pairs.append(((inside[0] - a) * MS_PER_S / fs, (b - inside[0]) * MS_PER_S / fs))
    f["RP_interval_ms"] = _median([a for a, _ in pairs]) if pairs else NAN
    f["P_to_next_R_ms"] = _median([b for _, b in pairs]) if pairs else NAN


def _regularity(values, tol_ms, max_period):
    """"regular", "regularly_irregular" or "irregular" from the repeat period (up to `max_period` beats) of an
    interval series; None with fewer values than a pattern needs."""
    from oset.ecg.rhythm.rhythm_repeat_period import rhythm_repeat_period
    if len(values) < PATTERN_MIN_CYCLES:
        return None
    # Smallest repeat period of the series within tol_ms: 1 is a regular rhythm; a longer period (up to max_period,
    # by default quadrigeminy) a repeating pattern of intervals; none fits: irregular.
    p = rhythm_repeat_period(values, tol_ms, max_period, PATTERN_MIN_CYCLES)
    if not np.isfinite(p):
        return "irregular"
    return "regular" if p == 1 else "regularly_irregular"


def _patterns(f, rec, bp, pr, per_rr, fs, lim):
    """The rhythm patterns: P waves per QRS, regularity of the R-R and P-P intervals, constant PR, a P wave before
    every QRS and a QRS after every P wave, PR lengthening up to a dropped QRS, and the presence of QRS complexes
    (`lim`: the tolerances and pattern lengths of beat_features)."""
    r, p_waves, activity = rec["r"], rec["p_waves"], rec["activity"]
    nb = len(r)
    # P waves per QRS; the regularity of the R-R and P-P intervals.
    if activity in FIBRILLATORY or nb < PAIR:
        f["P_QRS_ratio"] = NAN
    elif activity == "none":
        f["P_QRS_ratio"] = 0.0
    elif p_waves is None:
        f["P_QRS_ratio"] = NAN
    else:
        counts = [k for _, k in _p_per_rr(p_waves, r)]
        f["P_QRS_ratio"] = float(sum(counts) / len(counts))
    rr = [(r[i] - r[i - 1]) * MS_PER_S / fs for i in range(1, nb)]
    f["ventricular_rhythm"] = _regularity(rr, lim["rr_ms"], lim["max_period"])
    if activity in FIBRILLATORY or activity == "none" or p_waves is None:
        f["atrial_rhythm"] = None   # no detector supplies the regularity of flutter or fibrillatory waves
    else:
        f["atrial_rhythm"] = _regularity([(p_waves[i] - p_waves[i - 1]) * MS_PER_S / fs
                                          for i in range(1, len(p_waves))], lim["pp_ms"], lim["max_period"])
    # PR constant within lim["pr_ms"]; a P wave before every QRS; at most one atrial event per RR interval.
    f["PR_constant"] = NAN if pr is None or len(pr) < PAIR else _flag(
        max(v for _, v in pr) - min(v for _, v in pr) <= lim["pr_ms"])
    p_on = _p_onsets_without_edge_beat(bp)
    if any(_nm(p) for p in p_on) or not p_on:
        f["P_before_each_QRS"] = NAN
    else:
        f["P_before_each_QRS"] = _flag(all(p is not None for p in p_on))
    if p_waves is None or per_rr is None or not per_rr:
        f["QRS_after_each_P"] = NAN
    else:
        f["QRS_after_each_P"] = _flag(max(k for _, k in per_rr) <= 1)
    f["PR_lengthens_until_dropped_QRS"] = _pr_lengthens(r, p_waves, pr)
    f["QRS_complexes_present"] = _flag(nb > 0)


def _p_onsets_without_edge_beat(bp):
    """The beats' P onsets, the first left out when its P wave would start before the record: it is not delineated
    (NaN), it has a QRS onset, every other beat's P onset is delineated, and its QRS onset lies less than the median
    PR (samples) of the other beats after the record start."""
    pts = bp("p_onset")
    # The rule applies only when the first beat is the one undelineated P onset among enough beats.
    if len(pts) < EDGE_BEAT_MIN_BEATS or not _nm(pts[0]) or any(_nm(p) for p in pts[1:]):
        return pts
    # The first QRS onset is too close to the record start to hold a P wave of the usual PR (upper median).
    q = bp("qrs_onset")
    prs = [qq - pp for pp, qq in zip(pts[1:], q[1:]) if pp is not None and _is_num(qq)]
    if not _is_num(q[0]) or not prs or q[0] >= sorted(prs)[len(prs) // 2]:
        return pts
    return pts[1:]


def _pr_lengthens(r, p_waves, pr):
    """Two or more consecutive PR intervals lengthen and the RR interval after the last of them holds two or more
    atrial events (1.0); 0.0 when no such run; NaN without atrial events or PR intervals."""
    from oset.ecg.rhythm.rhythm_runs import rhythm_runs
    if p_waves is None or pr is None:
        return NAN
    # Atrial events per RR interval, keyed by the beat that closes it; runs of increasing PR over the beats.
    count = dict(_p_per_rr(p_waves, r))
    if not pr:
        return 0.0
    starts, lengths = rhythm_runs([v for _, v in pr], kind="monotone", index=[i for i, _ in pr], increasing=True,
                                  tol=0.0)
    # The RR interval after the last beat of the run holds a blocked atrial event: the QRS is dropped.
    for first, n in zip(starts, lengths):
        if count.get(int(first + n), 0) >= PAIR:
            return 1.0
    return 0.0


def _qrs_notched(splits, avg, leads, by_lead, fs, min_dip, min_peaks):
    """A QRS wave of one of the twelve leads with `min_peaks` (count; default 2) or more peaks on its side of the
    QRS-onset level, two peaks being separate when the signal turns back by more than `min_dip` (uV; no default):
    Kleene "or" over the waves."""
    unknown = False
    for ld in STANDARD_LEADS:
        if ld not in splits or splits[ld][0][0] == "nm":
            unknown = True
            continue
        st, w = splits[ld][0]
        if st != "ok":
            continue
        # The waves of the lead's QRS complex on the average beat, against the level at QRS onset.
        x = avg[leads.index(ld)]
        ref = ecg_reference_level(x, fs, by_lead[ld]["QRSon"], kind="point")
        for i in range(len(w["names"])):
            on, off, sign = float(w["onset"][i]), float(w["offset"][i]), int(w["sign"][i])
            if min_dip is None:
                # Without the limit: a wave that never changes direction is not notched; any other is unknown.
                n = ecg_wave_peaks(x, fs, on, off, sign=sign, ref=ref, min_dip=0.0)[0]
                if not np.isfinite(n) or n >= min_peaks:
                    unknown = True
            else:
                n = ecg_wave_peaks(x, fs, on, off, sign=sign, ref=ref, min_dip=float(min_dip))[0]
                if not np.isfinite(n):
                    unknown = True
                elif n >= min_peaks:
                    return 1.0
    return NAN if unknown else 0.0


def _first_beat(classes, wanted):
    """Index of the first beat of the `wanted` classes; None without one; NaN without classes."""
    if classes is None:
        return NAN
    hits = [i for i, c in enumerate(classes) if c in wanted]
    return hits[0] if hits else None


def _premature_escape(f, rec, bp, fs):
    """Is there a premature (escape) beat; the P wave, QRS duration and normality of the first one."""
    classes, normal = rec["classes"], rec["normal"]
    q = _beat_intervals(fs, bp("qrs_onset"), bp("qrs_offset"))
    p_on = bp("p_onset")
    for kind, wanted in (("premature", PREMATURE), ("escape", ESCAPE)):
        # beat: an index, None (no such beat) or NaN (the classes are not known: every feature is not measured).
        beat = _first_beat(classes, wanted)
        f[f"{kind}_beat"] = NAN if beat is not None and _nm(beat) else _flag(beat is not None)
        if beat is None or _nm(beat):
            p_kind, dur = None, NAN
        else:
            # The P wave's kind is a detection no detector supplies: "none" without a P wave, else not measured.
            p_kind = "none" if p_on[beat] is None else None
            by_beat = dict(q) if q is not None else {}
            dur = by_beat.get(beat, NAN)
        f[f"{kind}_beat_P"] = p_kind
        f[f"{kind}_beat_QRS_dur_ms"] = dur
    beat = _first_beat(classes, PREMATURE)
    if beat is None or _nm(beat) or normal is None:
        f["premature_beat_QRS_bizarre"] = NAN
    else:
        f["premature_beat_QRS_bizarre"] = _flag(not normal[beat])


def _r_on_t(rec, bp):
    """A ventricular premature beat after a conducted beat with its R peak after that beat's QRS end and at or before
    its T peak (its own, else its QRS onset plus the QRS-onset-to-T-peak time of the average beat): 1.0; NaN
    otherwise (a 10-s record cannot exclude the ambulatory finding)."""
    classes, r, g = rec["classes"], rec["r"], rec["global"]
    if classes is None:
        return NAN
    t_peaks, offs, ons = bp("t_peak"), bp("qrs_offset"), bp("qrs_onset")
    # Fallback T peak of a beat: its QRS onset plus the QRS-onset-to-T-peak time of the average beat.
    lag = g["T"] - g["QRSon"] if _is_num(g["T"]) and _is_num(g["QRSon"]) else None
    for i in range(1, len(classes)):
        if classes[i] not in VPC or classes[i - 1] not in R_ON_T_BEFORE:
            continue
        if _is_num(t_peaks[i - 1]):
            tp = t_peaks[i - 1]
        elif lag is not None and _is_num(ons[i - 1]):
            tp = ons[i - 1] + lag
        else:
            tp = None
        # The PVC's R peak falls after the previous beat's QRS end (else its R peak) and at or before its T peak.
        lo = offs[i - 1] if _is_num(offs[i - 1]) else r[i - 1]
        if tp is not None and lo < r[i] <= tp:
            return 1.0
    return NAN


def qrs_dur_no_j(f, by_lead, fs):
    """The longest lead QRS duration over the twelve leads whose J_wave_kind is "none"."""
    from oset.ecg.features.ecg_features_12lead import _duration, _extreme
    leads = [ld for ld in STANDARD_LEADS if f.get(f"J_wave_kind[{ld}]") == "none" and ld in by_lead]
    if not leads:
        return NAN
    durs = []
    for ld in leads:
        on, off = by_lead[ld]["QRSon"], by_lead[ld]["QRSoff"]
        durs.append(None if on is None or off is None else _duration(fs, on, off))
    return _extreme(durs, True)


def serial_features(f, priors, pick, thresholds):
    """STJ_prior_uV, Jpoint_dynamic, PTa_transient and P_configuration_change from the features of earlier ECGs of
    the same patient (`priors`, oldest first); NaN without them."""
    if pick not in PICKS:
        raise ValueError(f"prior_pick: {pick!r} is not one of {PICKS}")
    # The prior that STJ_prior reads (the earliest or the latest); the changes are ranges over all of them.
    priors = list(priors or [])
    prior = (priors[0] if pick == "earliest" else priors[-1]) if priors else None
    for ld in STJ_PRIOR_LEADS:
        f[f"STJ_prior_uV[{ld}]"] = _number(prior.get(f"STJ_uV[{ld}]")) if prior is not None else NAN
    # A change is the range of a feature over the earlier ECGs and this one, compared with its threshold.
    for ld in STANDARD_LEADS:
        f[f"Jpoint_dynamic[{ld}]"] = _at_least(_range(f, priors, f"STJ_uV[{ld}]"), thresholds["jpoint"]) \
            if priors else NAN
    if not priors:
        f["PTa_transient"] = f["P_configuration_change"] = NAN
        return
    f["PTa_transient"] = _any([_at_least(_range(f, priors, f"PTa_shift_uV[{ld}]"), thresholds["pta"])
                               for ld in STANDARD_LEADS])
    # A P configuration change: a change of the P amplitude or of the P duration in any lead.
    parts = []
    for ld in STANDARD_LEADS:
        parts.append(_at_least(_range(f, priors, f"P_amp_uV[{ld}]"), thresholds["p_amp"]))
        parts.append(_at_least(_range(f, priors, f"P_lead_dur_ms[{ld}]"), thresholds["p_dur"]))
    f["P_configuration_change"] = _any(parts)


def _range(f, priors, key):
    """Largest minus smallest value of `key` over the earlier ECGs and this one; NaN when one lacks it."""
    vals = [_number(p.get(key)) for p in priors] + [_number(f.get(key))]
    return NAN if any(not np.isfinite(v) for v in vals) else max(vals) - min(vals)


def _at_least(change, th):
    """1.0 when the change is at least `th`, 0.0 below; NaN without the change or the threshold (no default)."""
    if th is None or not np.isfinite(change):
        return NAN
    return _flag(change >= th)


def _any(parts):
    """Kleene "or": 1.0 if one holds, 0.0 if none can, else NaN."""
    if any(v == 1.0 for v in parts):
        return 1.0
    if all(v == 0.0 for v in parts):
        return 0.0
    return NAN
