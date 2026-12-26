"""
ecg_features_12lead - The diagnostic measurement set of a 12-lead ECG as a flat dict of named features: rate and
rhythm, global intervals and QTc, frontal axes, the QRS waves, P wave, ST segment and T wave of every lead, and the
QRS loop of the vectorcardiogram.

    f = ecg_features_12lead(ecg, fs, lead_names)                      # delineates with ecg_delineate_12lead
    f = ecg_features_12lead(None, fs, lead_names, delineation=out)    # from a delineation already made
    f, info = ecg_features_12lead(ecg, fs, lead_names, fuse_features=True, return_info=True)

The record is delineated by oset.ecg.delineation.ecg_delineate_12lead (its default: the Bayesian fusion of several
delineators, calibrated to `reference`), and every feature is measured on the average beat of each lead with the
fixed conventions below, so that the same definitions hold for every record and every reader of the dict.

Conventions:

* Amplitudes in uV against the level of the lead at its own QRS onset (P waves against the level at P onset); depths
  (Q, S, S', QS, J-point and T depressions) are magnitudes, 0 when the deflection is not negative.
* The QRS of a lead is split into Q, R, S, R', S' at the crossings of that level, a deflection counting as a wave
  when it is at least 20 uV and 6 ms (the CSE smallest wave, Kligfield et al. 2007, p. 5); a last wave that does
  not turn back by 20 uV from the J level is the signal running into a deviated J point, not a wave
  (oset.ecg.features.ecg_qrs_wave_labels). A QRS of one negative deflection is QS: Q and S are 0 there and its depth
  is QS_amp_uV. R and R', S and S', P and P' are distinct waves with distinct features.
* Global intervals (`global_intervals`): "global_points" (default) reads the global points of the delineation (the
  fused points by default); "lead_extremes" takes the earliest onset and the latest end over the twelve standard
  leads the record has (Kligfield et al. 2007, p. 6), leads without the wave left out, the T end of a lead whose T
  wave was not delineated left out of the QT. PR runs from P onset to QRS onset, QT from QRS onset to T end; QTc
  uses the mean RR interval of the record.
* Frontal axes (QRS, P and T) from the net deflections (largest positive plus largest negative wave of the QRS,
  P and T splits) of I and aVF, with aVF scaled by 2 / sqrt(3) (oset.ecg.features.ecg_frontal_axis), in
  (-180, 180].
* The J point of a lead is its QRS end. The isoelectric line of STJ_iso_uV is the mean of the PQ segment (P end to
  QRS onset) and of the TP segment: from the end of the previous beat's repolarization, placed on the average
  beat's axis as the latest of the global T end and any lead's U end minus the mean RR interval, to the lead's P
  onset (Antzelevitch et al. 2016, p. 9: "the isoelectric line (PQ and TP segments excluding U waves)").
* VCG: X, Y, Z estimated from I, II, V1-V6 by the Kors matrix (Kors et al. 1990), every lead taken against its
  value at the global QRS onset, the QRS loop from the global QRS onset to its end (by `global_intervals`); the
  spatial magnitude is (x^2 + y^2 + z^2)^(1/2) and the spatial velocity |dx| + |dy| + |dz| per second (Kligfield
  et al. 2007, p. 6); angles in (-180, 180]: frontal atan2(Y, X) (0 left, +90 inferior), horizontal atan2(Z, X)
  (0 left, +90 posterior).
* Rhythm from the R peaks and the atrial events (`atrial_peaks`; by default the P onsets of the beats whose P wave
  the delineation found): rates are 60000 / the mean interval. A discrete P wave that the delineation missed leaves
  a P-P interval spanning two or more atrial cycles; an interval of at least 1.5 times the lower median P-P is
  counted as round(interval / median) cycles, so the atrial rate is 60000 / the mean cycle. In fibrillation or
  flutter (`atrial_activity`) with `atrial_cycle_ms` given, the atrial rate is 60000 / that cycle.

* The measurements of the GE 12SL measurement matrix (GE HealthCare, Marquette 12SL ECG Analysis Program, Physician
  Guide, 2056246-007 Rev 2, 12SL v24, pp. 32-33 and 159-160; the PTB-XL+ 12SL features, Strodthoff et al. 2023)
  that the features above lack, per lead: ST_RR16_uV and ST_RR8_uV, the ST level at the J point plus 1/16 and 1/8
  of the mean RR interval (12SL's STM and STE), against the level at QRS onset; QRS_lead_dur_ms, the lead's QRS
  onset to QRS end; QRS_area_uVms, the signed (net) area of the lead's QRS against the level at QRS onset (uV x ms);
  Sp_dur_ms, the duration of S'; P_onset_amp_uV, the signal at the lead's P onset against the level at QRS onset
  (NaN without a P onset, absent or not delineated); P_signed_amp_uV, P_area_uVms (the first P wave: 12SL's P) and
  Pp_amp_uV, Pp_dur_ms, Pp_area_uVms (the second: P'), signed, against the line from P onset to P end (12SL's P
  baseline, so that PR-segment depression or a P wave on the preceding T does not enter the amplitudes);
  T_area_uVms (the first T wave) and Tp_amp_uV, Tp_dur_ms (the second: T'), signed, against the level at QRS onset
  (12SL's reference of the QRS, ST and T amplitudes), between T onset (else the J point) and T end. Global:
  T_axis_deg, the frontal T axis from the net T deflections of I and aVF (as the QRS and P axes). The waves are
  split at the crossings of the reference with the CSE smallest wave above (12SL counts a wave of at least
  160 uV x ms instead; 12SL v24 p. 159), so a small notch that 12SL merges may count here as a P' or T'. P_amp_uV
  is unchanged (the largest upright P component against the P-onset level); P_signed_amp_uV is the first component
  with its sign, against the 12SL P baseline. A component the wave does not have (P' of a monophasic P) is 0.

Detectors (`detections`, `run_detectors`): the 12-lead detectors are run on the delineation in the order
oset.ecg.pacing.pacing_analysis_12lead, oset.sqi.sqi_ecg_12lead (these two need `ecg`),
oset.ecg.rhythm.atrial_activity_12lead, oset.ecg.beats.beat_classify_12lead (needs `ecg`),
oset.ecg.rhythm.rhythm_analysis_12lead (needs the beat classes) and oset.ecg.morphology.ecg_morphology_{p, qrs,
st_t}_12lead, each taking the outputs of the earlier ones; a detector given in `detections` is used as given. The
detectors read the whole output of ecg_delineate_12lead ("ecg_filtered", "dominant", "beat_labels", "beat_lags",
"cluster_corr"): with a reduced delineation only the given detectors are used, and the features of a detector that
is neither given nor run are NaN (None for a label).

* Passed through: atrial_activity and atrial_cycle_ms (the arguments, else the atrial detector), P_waves,
  edge_beat_p_unobserved, RV_paced_rhythm, P_notch_interval_ms, P_terminal_axis_deg, QRS_equiphasic,
  tall_biphasic_RS_several_leads, QRS_bizarre, TU_fusion, U_prominent, secondary_STT_changes, rhythm,
  sinus_origin, av_conduction, AV_dissociation, PVC_morphology, V_run_morphology, short_coupled_PVC,
  chaotic_deflections, chaotic_ventricular_activity, paroxysmal_onset_or_termination, T_wave_alternans,
  blocked_APC_count; per lead: delta_wave, prominent_R, broad_S, monophasic_R, R_broad_notched_slurred,
  epsilon_wave (V1-V3), J_wave_kind, Jp_amp_uV, ST_shape, ST_morphology (V1-V3 and their high positions),
  ST_after_J_shape, ST_convex, T_biphasic, T_notched, T_prominent, T_symmetrical. QRS_dur_noJ_ms is the longest
  lead QRS duration over the standard leads whose J_wave_kind is "none".
* From the beats (their classes, the delineation's dominant beats, the per-beat points and the atrial events): the
  per-beat PR (PR_beats_median_ms, PR_beats_range_ms, PR_change_at_block_ms, PR_shortening_at_block_ms), the P-to-R
  ranges (P_to_R_range_ms, P_to_R_conducted_range_ms), RP_interval_ms and P_to_next_R_ms; the counts of premature
  (APC, JPC, VPC, VPC_per_10s) and escape beats (junctional, ventricular), non_premature_QRS_rate_bpm,
  ventricular_paced_pct and paced_pct; the ventricular runs (VPC_pairs_count, VPC_longest_run_count,
  VPC_run_rate_bpm, VPC_run_duration_s) and the bigeminal and trigeminal VPC cycles; the patterns P_QRS_ratio,
  ventricular_rhythm and atrial_rhythm ("regular", "regularly_irregular" or "irregular": intervals that agree
  within `rr_regular_tol_ms` (R-R, default 120 ms) and `pp_regular_tol_ms` (P-P, default 160 ms) repeat with
  period 1, or with a period of 2 to `pattern_max_period` (default 4) seen at least twice; atrial_rhythm is None in
  flutter or fibrillation), PR_constant (per-beat PR within `pr_constant_tol_ms`, default 40 ms),
  P_before_each_QRS (a first beat whose P wave would start before the record is left out), QRS_after_each_P,
  PR_lengthens_until_dropped_QRS and QRS_complexes_present; premature_beat and escape_beat, with the first such
  beat's P wave (_P: "none" when it has none, else None, as no detector gives the kind of P wave) and QRS duration
  (_QRS_dur_ms), and premature_beat_QRS_bizarre (the first premature beat is not of the dominant cluster);
  short_coupled_PVC_R_on_T (1.0 when a VPC's R peak falls between the QRS end and the T peak of the conducted beat
  before it, else NaN: a 10-s record cannot exclude it); and QRS_notched (a QRS wave of a standard lead with
  `qrs_notch_min_peaks` (default two) or more peaks separated by a turn back of at least `qrs_notch_min_dip_uv`;
  without that limit 0.0 when no wave changes direction, else NaN). The defaults of these tolerances and pattern
  lengths are OSET choices, kept from the ecg-diagnosis code, not published thresholds: teaching texts draw the line
  of sinus arrhythmia at a P-P variation of either 0.12 s or 0.16 s (the defaults use 120 ms for R-R and 160 ms for
  P-P); the definitions of a constant PR interval give no numeric tolerance (Barold and Herweg 2024), and 40 ms is
  one small square at 25 mm/s; 4 beats reaches quadrigeminy; two peaks are the least a notch makes.
* From earlier ECGs (`priors`, oldest first; the serial features are NaN without them): STJ_prior_uV of V2 and V3
  (from the ECG `prior_pick` names), Jpoint_dynamic per lead (the STJ_uV of this and the earlier ECGs spans at
  least `jpoint_dynamic_change_uv`), PTa_transient (PTa_shift_uV spans at least `pta_transient_change_uv` in some
  lead) and P_configuration_change (P_amp_uV or P_lead_dur_ms spans at least its limit in some lead). The limits
  have no defaults: a flag whose limit is not given is NaN. Flags combine by three-valued logic (a true part makes
  "any" true even when other parts are NaN).

Not computed here: the entries of the ecg-diagnosis neutral layer that no detector records (they stay absent from
the dict), and those that need data outside the ECG (low_HR_for_age, QTc_recovery4_ms, recording_condition).

Fused features (`fuse_features=True`, off by default): the four global intervals (PR, P duration, QRS duration,
QT; QTc follows the QT) are each estimated by every delineator of the feature calibration (our delineator, wavedet
and the third configurations of the point fusion, each run on the record with its calibrated parameters, the
interval read from its global points) and fused directly with oset.generic.statistics.fusion_blue: each method's
interval is corrected by its training bias and the corrected intervals are combined with the non-negative
minimum-variance weights of their training error covariance, a method farther than `gate_ms` from the median of the
corrected intervals left out. An interval is fused only when `fused_method` (default "ours", our delineator) gives
it (the presence of the wave is that method's). A feature calibration is a dict (or its JSON file) with "schema_version" (1), "reference", "methods"
({method name: its parameters: "fiducial_source", "delineator", "wavedet_params", "avg_kind", the keyword arguments
fiducial_source, delineator_params, wavedet_params and avg_kind of ecg_delineate_12lead}) and "quantities" ({interval
name: a calibration of oset.generic.statistics.fusion_blue_fit over those methods, fitted on the errors in ms of
each method's interval against the reference}). With `feature_calibration` None, the shipped calibration of
`reference` is used (oset/data/ecg_features_12lead_fusion_<reference>.json; see oset/data/README.md), fitted on
training records only: "12sl" against GE 12SL's global intervals on 400 PTB-XL records (PTB-XL+), "cardiologists"
against the cardiologists' marks of the LUDB and QTDB tuning halves (LUDB at 500 Hz, the earliest onset and latest
end over the leads; QTDB at 250 Hz, annotator q1c). The two readings are compared on records used for neither
calibration by the benchmark benchmarks/ecg-fiducial-points/features_fusion.
Two helpers of the fusion are public, for the calibration benchmarks (benchmarks/ecg-fiducial-points/features_calibrate.py
and features_fusion): method_kwargs(spec), the keyword arguments of ecg_delineate_12lead of one method's stored
parameters, and method_intervals(out, fs), the global intervals (ms) read from the global points of one delineation.

Without wavedet (`wavedet`): wavedet is an optional package with its own terms (see third_party/README.md), the
optional extra oset[wavedet].
The default delineation (the point fusion) and the feature fusion include wavedet-based methods (the feature
calibrations: "wavedet" and, for "cardiologists", "third:E_wd_Kron"). With wavedet="required" (default) a missing
extra stops with a ModuleNotFoundError that names the extra and the option. wavedet="exclude" leaves them out, even
when installed (the result is the same on every install): it is passed to the delineation run here (see
ecg_delineate_12lead) and, with fuse_features, the wavedet-based methods of the feature calibration are not run;
each interval is fused from the methods left with the calibration restricted to them (fusion_blue recomputes the
non-negative minimum-variance weights over the methods present, so they sum to 1 again and no NaN enters). A
WavedetExcludedWarning (oset.ecg.delineation.ecg_delineate_12lead) is issued by each fusion that leaves methods
out, the methods are listed in info["fusion"]["excluded"], and the results differ from those of the full fusions.

Missing values: a number that cannot be measured is NaN (a wave or point not delineated, a lead outside the average
beat, a segment that does not exist); a size of a wave that is absent is 0; an interval to or from an absent point
is NaN. Flags are 1.0 or 0.0, NaN when they cannot be decided (QS_complex, qR_pattern, rS_pattern and rsR_pattern:
when the QRS of the lead was not delineated); a label is a str, None when it cannot be decided.

Revision History:
    2026: First release (ecg-diagnosis project, the neutral measurement layer, ecg_diagnosis/neutral and
          ecg_diagnosis/measure); moved to OSET with the fused features and the detector, beat and serial features
    2026: Shipped calibrations of the fused features for both references (oset/data), fitted on the training
          lists after the refit of the point fusion
    2026: fused_method (the method that decides the wave's presence, formerly fixed to "ours"), the reason of the
          40 ms gate_ms in the help, the shipped calibration read as UTF-8
    2026: P_terminal_force_uVms, P_terminal_neg_amp_uV and P_terminal_neg_dur_ms are 0 for an absent P wave (the
          size of an absent wave), NaN only when the P wave was not measured
    2026: rr_regular_tol_ms, pp_regular_tol_ms, pr_constant_tol_ms, pattern_max_period and qrs_notch_min_peaks
          are inputs (formerly fixed; the defaults are the former values, results unchanged), documented as OSET
          defaults; the citation of an unpublished report removed
    2026: wavedet ("required", "exclude"): the delineation and the feature fusion can run without their
          wavedet-based methods (optional extra), with a WavedetExcludedWarning; a missing wavedet extra in the
          feature fusion now stops with the missing-dependency error (it was recorded as a failed method)
    2026 (v5.1.0): T_amp_uV, T_depth_uV and T_neg_depth_uV are 0 for an absent T wave (the size of an absent wave;
          they were NaN), NaN only when the T wave was not delineated; the convention of P_terminal_force_uVms for
          an entirely negative P wave is stated in the help (value unchanged)
    2026 (v5.1.0): ptf_monophasic ("whole_p" default, the value of 5.0.0, or "zero"): the P terminal force,
          depth and duration in V1 of an entirely negative P wave
    2026: The 12SL measurement-matrix keys (ST_RR16_uV, ST_RR8_uV, QRS_lead_dur_ms, QRS_area_uVms, Sp_dur_ms,
          P_onset_amp_uV, P_signed_amp_uV, P_area_uVms, Pp_amp_uV, Pp_dur_ms, Pp_area_uVms, T_area_uVms, Tp_amp_uV,
          Tp_dur_ms, T_axis_deg); every earlier key unchanged

Authors:
    Reza Sameni, 2026

References:
    Kligfield P, Gettes LS, Bailey JJ, et al. Recommendations for the standardization and interpretation of the
    electrocardiogram: part I. Circulation 2007;115:1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200
    Antzelevitch C, Yan GX, Ackerman MJ, et al. J-Wave syndromes expert consensus conference report. Heart Rhythm
    2016;13(10):e295-e324. doi:10.1016/j.hrthm.2016.05.024
    Kors JA, van Herpen G, Sittig AC, van Bemmel JH. Reconstruction of the Frank vectorcardiogram from standard
    electrocardiographic leads: diagnostic comparison of different methods. Eur Heart J 1990;11(12):1083-1092.
    doi:10.1093/oxfordjournals.eurheartj.a059647
    Hancock EW, Deal BJ, Mirvis DM, et al. AHA/ACCF/HRS recommendations for the standardization and interpretation
    of the electrocardiogram: part V. Circulation 2009;119:e251-e261. doi:10.1161/CIRCULATIONAHA.108.191097
    Surawicz B, Childers R, Deal BJ, Gettes LS. AHA/ACCF/HRS recommendations for the standardization and
    interpretation of the electrocardiogram: part III. Circulation 2009;119:e235-e240.
    doi:10.1161/CIRCULATIONAHA.108.191095 (qR, rS and rsR' patterns)
    GE HealthCare. Marquette 12SL ECG Analysis Program, Physician Guide, 2056246-007 Revision 2 (12SL v24, 2025),
    pp. 32-33 (STJ, STM, STE; the QRS-onset reference; the P baseline) and 159-160 (wave definition).
    Strodthoff N, Mehari T, Nagel C, et al. PTB-XL+, a comprehensive electrocardiographic feature dataset. Sci Data
    2023;10:279. doi:10.1038/s41597-023-02153-8 (the 12SL features and their descriptions)
    Rautaharju PM, Surawicz B, Gettes LS, et al. AHA/ACCF/HRS recommendations for the standardization and
    interpretation of the electrocardiogram: part IV. Circulation 2009;119:e241-e250.
    doi:10.1161/CIRCULATIONAHA.108.191096 (a lead's QT more than 40 ms from the others' may be in error)
    Barold SS, Herweg B. Mobitz type II second-degree atrioventricular block: a commonly overdiagnosed and
    misinterpreted arrhythmia. Front Cardiovasc Med 2024;11:1450705. doi:10.3389/fcvm.2024.1450705 (related
    material for pr_constant_tol_ms: constant PR intervals are defined without a numeric tolerance)
    ecg-diagnosis project (2026), the neutral measurement layer (ecg_diagnosis/neutral/extraction*.py).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import json
import math
import numbers
import warnings
from importlib.resources import files

import numpy as np

from oset.ecg.features import _features_12lead_detections as DET
from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.features.ecg_qrs_wave_labels import PRIME, ecg_qrs_wave_labels
from oset.ecg.features.ecg_reference_level import ecg_reference_level
from oset.ecg.features.ecg_wave_amplitude import ecg_wave_amplitude
from oset.ecg.features.ecg_wave_area import ecg_wave_area
from oset.ecg.features.qt_correction import METHODS as QTC_METHODS
from oset.ecg.features.qt_correction import qt_correction
from oset.ecg.features.vcg_magnitude import vcg_magnitude
from oset.ecg.features.vcg_max_vector import vcg_max_vector
from oset.ecg.features.vcg_mean_spatial_velocity import vcg_mean_spatial_velocity
from oset.ecg.features.vcg_mean_vector import vcg_mean_vector
from oset.ecg.features.vcg_plane_angle import vcg_plane_angle
from oset.ecg.features.vcg_rotation_index import vcg_rotation_index

NAN = float("nan")
MS_PER_S = 1000.0               # ms per s
MS_PER_MIN = 60000.0            # ms per minute: rate (bpm) = 60000 / interval (ms)
UV_PER_MV = 1000.0              # uV per mV
STANDARD_LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
VCG_LEADS = ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")    # the independent leads of the Kors matrix
CSE_MIN_AMP_UV = 20.0           # uV: the smallest wave of the CSE (Kligfield et al. 2007, p. 5)
CSE_MIN_DUR_MS = 6.0            # ms: ... and its shortest duration
ST80_MS = 80.0                  # ms after the J point: ST80
ST_J40_MS = 40.0                # ms after the J point: the ST level 40 ms after J
ST_RR16 = 1.0 / 16.0            # of the mean RR after the J point: GE 12SL's STM (12SL Physician Guide v24, p. 33)
ST_RR8 = 1.0 / 8.0              # of the mean RR after the J point: GE 12SL's STE (ibid.)
MISSED_P_RATIO = 1.5            # unitless: a P-P of at least this many median cycles spans a missed P wave
ROUND_HALF = 0.5                # cycles: round(interval / median cycle) as floor(x + 1/2)
FULL_TURN_DEG = 360.0           # deg
HALF_TURN_DEG = 180.0           # deg
GLOBAL_INTERVALS = ("global_points", "lead_extremes")
FIBRILLATORY = ("fibrillation", "flutter")
REFERENCES = ("12sl", "cardiologists")
#: the fused intervals: name -> (start point, end point) of the delineation's global points
FUSED_INTERVALS = {"PR_interval_ms": ("Pon", "QRSon"), "P_dur_ms": ("Pon", "Poff"),
                   "QRS_dur_ms": ("QRSon", "QRSoff"), "QT_interval_ms": ("QRSon", "Toff")}
#: the shipped calibrations of the fused features (oset/data), by reference
CALIBRATIONS = {"12sl": "ecg_features_12lead_fusion_12sl.json",
                "cardiologists": "ecg_features_12lead_fusion_cardiologists.json"}
CALIBRATION_SCHEMA = 1
#: the delineator's point names -> OSET's fiducial names
POINT_NAMES = {"p_onset": "Pon", "p_peak": "P", "p_offset": "Poff", "qrs_onset": "QRSon", "qrs_offset": "QRSoff",
               "t_onset": "Ton", "t_peak": "T", "t_offset": "Toff", "u_onset": "Uon", "u_peak": "U",
               "u_offset": "Uoff"}
#: the parameters of a fusion method (as stored in a calibration) -> the keyword arguments of ecg_delineate_12lead
METHOD_KEYS = {"fiducial_source": "fiducial_source", "delineator": "delineator_params",
               "wavedet_params": "wavedet_params", "avg_kind": "avg_kind"}
_CACHE = {}


def _absent(v):
    """A point that was looked for and is not there (None)."""
    return v is None


def _nm(v):
    """A point that was not delineated, or not measured (NaN)."""
    return v is not None and isinstance(v, float) and math.isnan(v)


def _has(v):
    """A point that was delineated and is present (neither None nor NaN)."""
    return v is not None and not (isinstance(v, float) and math.isnan(v))


def _points(named):
    """{fiducial: float, None (absent) or NaN (not delineated)} of one named point dict of the delineator."""
    out = {}
    for k, f in POINT_NAMES.items():
        if k not in named:
            out[f] = NAN
        else:
            out[f] = None if named[k] is None else float(named[k])
    return out


def _duration(fs, a, b):
    """b - a in ms; NaN when either point is absent or not delineated."""
    return (b - a) * MS_PER_S / fs if _has(a) and _has(b) else NAN


def _extreme(values, latest, skip_nm=False):
    """The earliest (or latest) of the leads' points, absent leads left out: NaN when a lead's point was not
    delineated (unless `skip_nm`, which leaves such leads out too), when nothing is left, or every lead is absent;
    on a tie the first lead in order."""
    used = []
    for v in values:
        if _nm(v):
            if skip_nm:
                continue
            return NAN
        if v is not None:
            used.append(v)
    if not used:
        return NAN
    return max(used) if latest else min(used)


def _normalize_deg(angle):
    """`angle` in (-180, 180] (deg)."""
    a = (angle + HALF_TURN_DEG) % FULL_TURN_DEG
    if a == 0.0:
        a = FULL_TURN_DEG
    return a - HALF_TURN_DEG


def _state(on, off):
    """The state of a wave from its bounds: "nm" (a bound not delineated), "absent" (a bound absent) or "ok"."""
    if _nm(on) or _nm(off):
        return "nm"
    if _absent(on) or _absent(off):
        return "absent"
    return "ok"


def _split(x, fs, on, off, kind):
    """(state, waves) of the QRS (kind "qrs") or P wave ("wave") of one lead against its level at the onset; state
    "nm" when the split cannot be measured (a bound not delineated, or outside the beat)."""
    st = _state(on, off)
    if st == "nm":
        return "nm", None
    if st == "absent":
        return "absent", ecg_qrs_wave_labels(x, fs, NAN, NAN, kind=kind, name="P", absent=True)
    ref = ecg_reference_level(x, fs, on, kind="point")
    if kind == "qrs":
        w = ecg_qrs_wave_labels(x, fs, on, off, kind="qrs", ref=ref, min_amp=CSE_MIN_AMP_UV,
                                min_dur_ms=CSE_MIN_DUR_MS, qs_as="QS", terminal_return=CSE_MIN_AMP_UV)
    else:
        w = ecg_qrs_wave_labels(x, fs, on, off, kind="wave", name="P", ref=ref, min_amp=CSE_MIN_AMP_UV,
                                min_dur_ms=CSE_MIN_DUR_MS)
    if math.isnan(w["polarity_code"]):
        return "nm", None
    return "ok", w


def _wave(w, name, what):
    """Field `what` ("amp", "dur", "peak") of the named wave; 0 for a size of a wave that is not there, None for its
    position."""
    if name in w["names"]:
        return float(w[what][w["names"].index(name)])
    return None if what == "peak" else 0.0


def _pick(w, which, sign=None):
    """Index of the first, last or largest (|amp|, the first of equals) wave, among those of `sign`; None if none."""
    idx = [i for i in range(len(w["names"])) if sign is None or w["sign"][i] == sign]
    if not idx:
        return None
    if which == "first":
        return idx[0]
    if which == "last":
        return idx[-1]
    best = idx[0]
    for i in idx[1:]:
        if abs(w["amp"][i]) > abs(w["amp"][best]):
            best = i
    return best


def _amp_of(w, which, sign=None):
    """Signed amplitude of the first, last or largest wave (of `sign`); 0 when there is none."""
    i = _pick(w, which, sign)
    return 0.0 if i is None else float(w["amp"][i])


def _net(st, w):
    """Largest positive plus largest negative wave amplitude (0 for a sign without a wave); NaN when not measured."""
    if st == "nm":
        return NAN
    if st == "absent":
        return 0.0
    return _amp_of(w, "largest", 1) + _amp_of(w, "largest", -1)


def _qrs_features(f, lead, x, fs, p):
    """The QRS waves of one lead (sizes, times, net and peak-to-peak deflection, patterns)."""
    on, off = p["QRSon"], p["QRSoff"]
    st, w = _split(x, fs, on, off, "qrs")
    sizes = (("Q_amp_uV", "Q", "amp", True), ("R_amp_uV", "R", "amp", False), ("Rp_amp_uV", "R" + PRIME, "amp", False),
             ("S_amp_uV", "S", "amp", True), ("Sp_amp_uV", "S" + PRIME, "amp", True), ("QS_amp_uV", "QS", "amp", True),
             ("Q_dur_ms", "Q", "dur", False), ("R_dur_ms", "R", "dur", False), ("S_dur_ms", "S", "dur", False),
             ("Rp_dur_ms", "R" + PRIME, "dur", False), ("QS_dur_ms", "QS", "dur", False))
    # Sizes: magnitudes for the negative waves; 0 for a wave the complex does not have, or an absent QRS.
    for key, name, what, mag in sizes:
        if st == "nm":
            v = NAN
        elif st == "absent":
            v = 0.0
        else:
            v = _wave(w, name, what)
            v = abs(v) if mag else v
        f[f"{key}[{lead}]"] = v
    ok = st == "ok"
    # R peak time: QRS onset to the peak of the last positive wave (R' when there is one); the initial r peak
    # time: to the peak of the first wave when it is positive, 0 when the QRS starts negative.
    last_pos = _pick(w, "last", 1) if ok else None
    f[f"R_peak_time_ms[{lead}]"] = _duration(fs, on, float(w["peak"][last_pos])) if last_pos is not None else NAN
    first = _pick(w, "first") if ok else None
    if not ok:
        f[f"R_initial_peak_time_ms[{lead}]"] = NAN
    elif first is None or w["sign"][first] < 0:
        f[f"R_initial_peak_time_ms[{lead}]"] = 0.0
    else:
        f[f"R_initial_peak_time_ms[{lead}]"] = _duration(fs, on, float(w["peak"][first]))
    r_peak = _wave(w, "R", "peak") if ok else None
    f[f"R1_peak_time_ms[{lead}]"] = _duration(fs, on, r_peak) if r_peak is not None else NAN
    # Net and peak-to-peak deflection.
    f[f"QRS_net_uV[{lead}]"] = _net(st, w)
    f[f"QRS_pp_uV[{lead}]"] = (NAN if st == "nm" else 0.0 if st == "absent"
                               else _amp_of(w, "largest", 1) - _amp_of(w, "largest", -1))
    # Patterns of the named waves (Hancock et al. 2009, p. 3 and Surawicz et al. 2009 for qR, rS, rsR').
    names = tuple(w["names"]) if ok else ()

    def amp(n):
        return abs(w["amp"][names.index(n)])
    flags = {"QS_complex": names == ("QS",),
             "qR_pattern": names == ("Q", "R") and amp("Q") < amp("R"),
             "rS_pattern": names == ("R", "S") and amp("R") < amp("S"),
             "rsR_pattern": names[:3] == ("R", "S", "R" + PRIME)}
    for key, v in flags.items():
        f[f"{key}[{lead}]"] = float(v) if ok else NAN
    return st, w


def _p_features(f, lead, x, fs, p):
    """The P wave of one lead (largest upright component, initial positive component, duration)."""
    st, w = _split(x, fs, p["Pon"], p["Poff"], "wave")
    if st == "nm":
        amp = ini = NAN
    elif st == "absent":
        amp = ini = 0.0
    else:
        amp = _amp_of(w, "largest", 1)
        first = _pick(w, "first")
        ini = 0.0 if first is not None and w["sign"][first] < 0 else _amp_of(w, "first", 1)
    f[f"P_amp_uV[{lead}]"] = amp
    f[f"P_initial_pos_uV[{lead}]"] = ini
    f[f"P_lead_dur_ms[{lead}]"] = _duration(fs, p["Pon"], p["Poff"])
    return st, w


def _mean_level(x, fs, a, b):
    """Mean of the lead over [a, b] (exact for the piecewise-linear signal); NaN when a bound is missing."""
    if not (_has(a) and _has(b)):
        return NAN
    return ecg_reference_level(x, fs, a, b, kind="mean")


def _value(x, fs, at, ref, offset_ms=0.0):
    """The signal at `at` + offset_ms minus `ref` (NaN when a point or the level is missing)."""
    if not _has(at) or not np.isfinite(ref):
        return NAN
    return ecg_wave_amplitude(x, fs, at, kind="value", ref=ref, offset_ms=offset_ms)


def _depth(v):
    """The depth of the negative part of a signed amplitude, max(0, -v) (NaN kept)."""
    return v if math.isnan(v) else max(0.0, -v)


def _repolarization(f, lead, x, fs, p, tp_start):
    """The ST segment, T and U waves of one lead."""
    ref = ecg_reference_level(x, fs, p["QRSon"], kind="point") if _has(p["QRSon"]) else NAN
    j = p["QRSoff"]
    stj = _value(x, fs, j, ref)
    f[f"STJ_uV[{lead}]"] = stj
    f[f"STJ_depression_uV[{lead}]"] = _depth(stj)
    f[f"ST80_uV[{lead}]"] = _value(x, fs, j, ref, ST80_MS)
    f[f"ST_J40_uV[{lead}]"] = _value(x, fs, j, ref, ST_J40_MS)
    # The PR (PQ) segment and the TP segment (end of the previous beat's repolarization to P onset); no TP segment
    # when that end lies at or after P onset (a fast rate at which T runs into P).
    pq = _mean_level(x, fs, p["Poff"], p["QRSon"])
    tp = NAN
    if np.isfinite(tp_start) and _has(p["Pon"]) and tp_start < p["Pon"]:
        tp = _mean_level(x, fs, tp_start, p["Pon"])
    f[f"STJ_iso_uV[{lead}]"] = _value(x, fs, j, (pq + tp) / 2.0) if np.isfinite(pq) and np.isfinite(tp) else NAN
    f[f"STJ_PR_depression_uV[{lead}]"] = _depth(_value(x, fs, j, pq)) if np.isfinite(pq) else NAN
    f[f"PTa_shift_uV[{lead}]"] = pq - tp if np.isfinite(pq) and np.isfinite(tp) else NAN
    # T amplitude at the T peak; without one, the extreme farthest from the level between T onset (or the J point)
    # and T end. An absent T wave (the delineation marks neither a T peak nor a T end) has size 0: the missing-value
    # rule of the module, as for the P and U waves; NaN only for a T wave that was not delineated.
    t_absent = _absent(p["T"]) and _absent(p["Toff"])
    if t_absent:
        t_amp = 0.0
    elif _has(p["T"]):
        t_amp = _value(x, fs, p["T"], ref)
    else:
        start = p["Ton"] if _has(p["Ton"]) else j
        t_amp = (ecg_wave_amplitude(x, fs, start, p["Toff"], kind="extreme", ref=ref, extreme="abs")
                 if _has(start) and _has(p["Toff"]) and np.isfinite(ref) else NAN)
    f[f"T_amp_uV[{lead}]"] = t_amp
    f[f"T_depth_uV[{lead}]"] = _depth(t_amp)
    low = (ecg_wave_amplitude(x, fs, j, p["Toff"], kind="extreme", ref=ref, extreme="min")
           if _has(j) and _has(p["Toff"]) and np.isfinite(ref) else NAN)
    f[f"T_neg_depth_uV[{lead}]"] = 0.0 if t_absent else _depth(low)
    # U amplitude at the U peak; 0 when the delineation marks no U wave.
    f[f"U_amp_uV[{lead}]"] = 0.0 if _absent(p["U"]) else _value(x, fs, p["U"], ref)


def _components(x, fs, on, off, name, ref):
    """(state, waves) of the P or T wave (`name`) of one lead split at the crossings of `ref` (a level or the line
    of ecg_reference_level), the CSE smallest wave counting; state "nm" when it cannot be measured."""
    st = _state(on, off)
    if st == "nm":
        return "nm", None
    if st == "absent":
        return "absent", ecg_qrs_wave_labels(x, fs, NAN, NAN, kind="wave", name=name, absent=True)
    w = ecg_qrs_wave_labels(x, fs, on, off, kind="wave", name=name, ref=ref, min_amp=CSE_MIN_AMP_UV,
                            min_dur_ms=CSE_MIN_DUR_MS)
    if math.isnan(w["polarity_code"]):
        return "nm", None
    return "ok", w


def _component(split, i, what):
    """Field `what` ("amp", "dur", "area") of the i-th wave of a split (0: P, T or the first QRS wave; 1: P', T');
    0 for a wave that is not there (the size of an absent wave), NaN when the split was not measured."""
    st, w = split
    if st == "nm":
        return NAN
    if st == "absent" or i >= len(w["names"]):
        return 0.0
    return float(w[what][i])


def _lead_measurements(f, lead, x, fs, p, rr_mean, qrs_split):
    """The measurements of the GE 12SL measurement matrix that the other per-lead features lack (module help): ST
    at J + RR/16 and J + RR/8, the lead's QRS duration and area, S' duration, P onset level, the P and P' and the T
    and T' waves. Returns the T split (for the T axis)."""
    ref = ecg_reference_level(x, fs, p["QRSon"], kind="point") if _has(p["QRSon"]) else NAN
    j = p["QRSoff"]
    # ST levels at fractions of the mean RR interval after the J point, against the level at QRS onset.
    for key, frac in (("ST_RR16_uV", ST_RR16), ("ST_RR8_uV", ST_RR8)):
        f[f"{key}[{lead}]"] = (ecg_wave_amplitude(x, fs, j, kind="value", ref=ref, rr_fraction=frac, rr_ms=rr_mean)
                               if _has(j) and np.isfinite(ref) and np.isfinite(rr_mean) else NAN)
    # The lead's QRS: duration (onset to end), net area against the QRS-onset level, S' duration.
    st = qrs_split[0]
    f[f"QRS_lead_dur_ms[{lead}]"] = _duration(fs, p["QRSon"], j)
    if st == "nm":
        f[f"QRS_area_uVms[{lead}]"] = NAN
    elif st == "absent":
        f[f"QRS_area_uVms[{lead}]"] = 0.0
    else:
        f[f"QRS_area_uVms[{lead}]"] = ecg_wave_area(x, fs, p["QRSon"], j, mode="signed", ref=ref)
    f[f"Sp_dur_ms[{lead}]"] = NAN if st == "nm" else 0.0 if st == "absent" else _wave(qrs_split[1], "S" + PRIME, "dur")
    # The level at P onset against the QRS-onset level; NaN without a P onset.
    f[f"P_onset_amp_uV[{lead}]"] = _value(x, fs, p["Pon"], ref)
    # P and P' against the line from P onset to P end (12SL's P baseline), signed; their durations and areas.
    pon, poff = p["Pon"], p["Poff"]
    line = (ecg_reference_level(x, fs, pon, poff, kind="line") if _has(pon) and _has(poff) else NAN)
    ps = _components(x, fs, pon, poff, "P", line)
    f[f"P_signed_amp_uV[{lead}]"] = _component(ps, 0, "amp")
    f[f"P_area_uVms[{lead}]"] = _component(ps, 0, "area")
    f[f"Pp_amp_uV[{lead}]"] = _component(ps, 1, "amp")
    f[f"Pp_dur_ms[{lead}]"] = _component(ps, 1, "dur")
    f[f"Pp_area_uVms[{lead}]"] = _component(ps, 1, "area")
    # T and T' against the QRS-onset level, from T onset (else the J point) to T end, signed.
    start = p["Ton"] if _has(p["Ton"]) else j
    ts = _components(x, fs, start, p["Toff"], "T", ref)
    f[f"T_area_uVms[{lead}]"] = _component(ts, 0, "area")
    f[f"Tp_amp_uV[{lead}]"] = _component(ts, 1, "amp")
    f[f"Tp_dur_ms[{lead}]"] = _component(ts, 1, "dur")
    return ts


def _rhythm(f, r_peaks, atrial_peaks, fs, atrial_activity, atrial_cycle_ms):
    """Rates, intervals and regularity from the R peaks and the atrial events."""
    from oset.ecg.rhythm.rhythm_regularity import rhythm_regularity
    rr = rhythm_regularity(r_peaks, atrial_peaks, fs)
    f["ventricular_rate_bpm"] = rr["ventricular_rate"]
    f["atrial_rate_bpm"] = _atrial_rate(rr, atrial_activity, atrial_cycle_ms)
    for key, src in (("RR_mean_ms", "rr_mean"), ("RR_sd_ms", "rr_sd"), ("RR_cv_ratio", "rr_cv"),
                     ("RR_range_ms", "rr_range"), ("RR_variation_pct", "rr_range_pct"), ("PP_mean_ms", "pp_mean"),
                     ("PP_sd_ms", "pp_sd"), ("PP_cv_ratio", "pp_cv"), ("PP_range_ms", "pp_range"),
                     ("PP_variation_pct", "pp_range_pct"), ("atrial_per_RR_mean_count", "atrial_per_rr_mean"),
                     ("atrial_per_RR_mode_count", "atrial_per_rr_mode"), ("atrial_events_count", "atrial_count"),
                     ("R_peaks_count", "ventricular_count")):
        f[key] = float(rr[src])
    f["RR_max_ms"] = float(np.max(rr["rr"])) if rr["rr"].size else NAN
    per = rr["atrial_per_rr"]
    f["atrial_per_RR_min_count"] = float(np.min(per)) if per.size else NAN
    f["atrial_per_RR_max_count"] = float(np.max(per)) if per.size else NAN
    return rr


def _atrial_rate(rr, activity, cycle_ms):
    """The atrial rate (bpm): of the flutter or fibrillatory cycle when given, else of the atrial events, with the
    P waves the delineation missed counted (module help)."""
    if activity in FIBRILLATORY:
        if cycle_ms is not None and np.isfinite(cycle_ms) and cycle_ms > 0:
            return MS_PER_MIN / float(cycle_ms)
        return float(rr["atrial_rate"])
    pp = [float(v) for v in rr["pp"]]
    if not np.isfinite(rr["atrial_rate"]) or len(pp) < 2:
        return float(rr["atrial_rate"])
    # The lower median P-P is the reference cycle: with as many spanning intervals as single ones the single cycle
    # is kept.
    ref = sorted(pp)[(len(pp) - 1) // 2]
    if ref <= 0:
        return float(rr["atrial_rate"])
    # An interval of at least MISSED_P_RATIO reference cycles spans round(interval / ref) cycles (missed P waves).
    cycles = sum(max(1, int(v / ref + ROUND_HALF)) if v >= MISSED_P_RATIO * ref else 1 for v in pp)
    if cycles == len(pp):
        return float(rr["atrial_rate"])
    return MS_PER_MIN / (sum(pp) / cycles)


def _vcg(f, avg, leads, fs, on, off):
    """The QRS loop of the Kors VCG from `on` to `off` (samples of the average beat)."""
    from oset.ecg.modeling.vcg_construction import vcg_construction
    keys = ("VCG_QRS_max_mag_uV", "VCG_QRS_max_time_ms", "VCG_QRS_max_frontal_deg", "VCG_QRS_max_horizontal_deg",
            "VCG_QRS_mean_frontal_deg", "VCG_QRS_mean_horizontal_deg", "VCG_QRS_horizontal_rotation_pct",
            "VCG_QRS_spatial_velocity_mean_ratio")
    for k in keys:
        f[k] = NAN
    n = avg.shape[1]
    if not (_has(on) and _has(off)) or off <= on or any(ld not in leads for ld in VCG_LEADS):
        return
    if not (0 <= on <= n - 1 and 0 <= off <= n - 1):
        return
    # Every lead against its value at the QRS onset, in mV, so that the loop starts at the origin.
    rows = []
    # A non-finite sample in an independent lead makes the whole loop undefined (features left NaN).
    for ld in VCG_LEADS:
        x = avg[leads.index(ld)]
        if not np.all(np.isfinite(x)):
            return
        rows.append((1.0 / UV_PER_MV) * (np.asarray(x, dtype=float) - ecg_reference_level(x, fs, on, kind="point")))
    xyz = vcg_construction(np.stack(rows), list(VCG_LEADS), method="kors")
    # The maximum spatial vector, its time from the onset and its angles.
    k, v = vcg_max_vector(xyz, on, off)
    if np.isfinite(k):
        f["VCG_QRS_max_mag_uV"] = float(vcg_magnitude(v[:, None], None)[0]) * UV_PER_MV
        f["VCG_QRS_max_time_ms"] = (k - on) * MS_PER_S / fs
        f["VCG_QRS_max_frontal_deg"] = _angle(v, "frontal")
        f["VCG_QRS_max_horizontal_deg"] = _angle(v, "horizontal")
    # The mean vector (the areas over the QRS), the rotation of the horizontal loop and the mean spatial velocity.
    m = vcg_mean_vector(xyz, on, off)
    f["VCG_QRS_mean_frontal_deg"] = _angle(m, "frontal")
    f["VCG_QRS_mean_horizontal_deg"] = _angle(m, "horizontal")
    f["VCG_QRS_horizontal_rotation_pct"] = float(vcg_rotation_index(xyz, on, off, plane="horizontal"))
    f["VCG_QRS_spatial_velocity_mean_ratio"] = float(vcg_mean_spatial_velocity(xyz, fs, on, on + 1.0 * (off - on),
                                                                               norm="sum_abs"))


def _angle(v, plane):
    """Angle (deg, in (-180, 180]) of the projection of the vector `v` on `plane`; NaN when undefined."""
    deg = vcg_plane_angle(np.asarray(v, dtype=float), plane)
    return _normalize_deg(float(deg)) if np.isfinite(deg) else NAN


def _load_feature_calibration(calibration, reference):
    """The feature calibration (dict, JSON path, or None for the shipped one of `reference`), checked."""
    from oset.generic.statistics.fusion_blue_load import fusion_blue_load
    if calibration is None:
        if reference not in CALIBRATIONS:
            raise ValueError(f"reference: {reference!r} is not one of {REFERENCES}")
        key = CALIBRATIONS[reference]
        if key not in _CACHE:
            path = files("oset.data").joinpath(key)
            if not path.is_file():
                raise ValueError(f"feature calibration: the package holds none for reference {reference!r} "
                                 f"(oset/data/{key}); pass feature_calibration")
            _CACHE[key] = json.loads(path.read_text(encoding="utf-8"))
        cal = _CACHE[key]
    elif isinstance(calibration, dict):
        cal = calibration
    else:
        with open(calibration, encoding="utf-8") as fh:
            cal = json.load(fh)
    if cal.get("schema_version") != CALIBRATION_SCHEMA:
        raise ValueError(f"feature calibration: schema_version {cal.get('schema_version')!r}, expected "
                         f"{CALIBRATION_SCHEMA}")
    missing = [q for q in FUSED_INTERVALS if q not in cal.get("quantities", {})]
    if missing or "methods" not in cal:
        raise ValueError(f"feature calibration: 'methods' and the quantities {list(FUSED_INTERVALS)} are needed "
                         f"(missing: {missing})")
    out = dict(cal)
    out["quantities"] = {q: fusion_blue_load(cal["quantities"][q]) for q in FUSED_INTERVALS}
    for q, c in out["quantities"].items():
        bad = [m for m in c["method_names"] if m not in cal["methods"]]
        if bad:
            raise ValueError(f"feature calibration: {q} names methods without parameters: {bad}")
    for spec in cal["methods"].values():
        method_kwargs(spec)     # a parameter ecg_delineate_12lead does not take is a calibration error, not a failure
    return out


def method_intervals(out, fs):
    """{interval name: ms} of the global points of one delineation (NaN when a point is missing)."""
    g = out["global_points"]
    return {q: _duration(fs, float(g[a]), float(g[b])) if np.isfinite(g[a]) and np.isfinite(g[b]) else NAN
            for q, (a, b) in FUSED_INTERVALS.items()}


def method_kwargs(spec):
    """The keyword arguments of ecg_delineate_12lead of one fusion method's stored parameters."""
    bad = sorted(set(spec) - set(METHOD_KEYS))
    if bad:
        raise ValueError(f"feature calibration: method parameters {bad} are not supported")
    return {METHOD_KEYS[k]: v for k, v in spec.items()}


def _fuse(ecg, fs, lead_names, cal, gate_ms, fused_method, wavedet="required"):
    """{interval: fused ms} and the fusion info, every method of the calibration run on the record; an interval that
    `fused_method` (a method of the calibration, or None) does not give is not fused (NaN). The methods whose
    fiducial_source is "wavedet" need the extra oset[wavedet]: with `wavedet` "exclude" they are not run (NaN
    intervals, left out by fusion_blue; listed in "excluded", with a WavedetExcludedWarning)."""
    from oset.ecg.delineation._delineate_12lead import WavedetExcludedWarning
    from oset.ecg.delineation.ecg_delineate_12lead import ParamError, ecg_delineate_12lead
    from oset.generic.statistics.fusion_blue import fusion_blue
    names = sorted({m for c in cal["quantities"].values() for m in c["method_names"]})
    wd = [m for m in names if cal["methods"][m].get("fiducial_source") == "wavedet"]
    excluded = wd if wavedet == "exclude" else []
    if excluded:
        warnings.warn(f'wavedet="exclude": the feature fusion ran without its wavedet-based methods {wd}; its results '
                      "differ from those of the full fusion", WavedetExcludedWarning, stacklevel=3)
    values, failed = {}, {}
    for m in names:
        if m in excluded:
            values[m] = dict.fromkeys(FUSED_INTERVALS, NAN)
            continue
        try:
            values[m] = method_intervals(ecg_delineate_12lead(ecg, fs, lead_names, **method_kwargs(cal["methods"][m])),
                                         fs)
        except ParamError:
            raise               # a configuration error is not a missing interval
        except ImportError as e:    # a missing install (e.g. oset[wavedet]) is not a missing interval either
            if m not in wd:
                raise
            raise ModuleNotFoundError(f"ecg_features_12lead (fuse_features), method {m!r}: {e}; or pass "
                                      'wavedet="exclude" to fuse without the wavedet-based methods (an install without the optional wavedet package; '
                                      "a warning is issued and the results differ from the full fusion)",
                                      name=getattr(e, "name", None)) from e
        except Exception as e:  # noqa: BLE001 - a method that fails on this record gives no interval
            failed[m] = repr(e)
            values[m] = dict.fromkeys(FUSED_INTERVALS, NAN)
    fused, info = {}, {"values": values, "failed": failed, "excluded": excluded, "weights": {}, "variance": {}}
    for q, c in cal["quantities"].items():
        row = np.array([values[m][q] for m in c["method_names"]], dtype=float)
        # The wave's presence is fused_method's: an interval that method does not give is not fused.
        if fused_method in c["method_names"] and not np.isfinite(values[fused_method][q]):
            fused[q] = NAN
            continue
        est, w, inf = fusion_blue(row, c, gate=gate_ms)
        fused[q] = float(est)
        info["weights"][q] = {m: float(wi) for m, wi in zip(c["method_names"], w)}
        info["variance"][q] = float(inf["variance"])
    return fused, info


def _rhythm_limits(rr_ms, pp_ms, pr_ms, max_period, notch_peaks):
    """The `limits` of DET.beat_features, checked: tolerances finite and >= 0 (ms), the pattern period an integer
    >= 1 (beats), the notch peaks an integer >= 2 (count)."""
    out = {}
    for name, key, v in (("rr_regular_tol_ms", "rr_ms", rr_ms), ("pp_regular_tol_ms", "pp_ms", pp_ms),
                         ("pr_constant_tol_ms", "pr_ms", pr_ms)):
        if not isinstance(v, numbers.Real) or isinstance(v, bool) or not (np.isfinite(v) and v >= 0):
            raise ValueError(f"{name}: {v!r} is not a finite non-negative number (ms)")
        out[key] = float(v)
    for name, key, v, least in (("pattern_max_period", "max_period", max_period, 1),
                                ("qrs_notch_min_peaks", "notch_peaks", notch_peaks, 2)):
        if not isinstance(v, numbers.Integral) or isinstance(v, bool) or v < least:
            raise ValueError(f"{name}: {v!r} is not an integer of at least {least}")
        out[key] = int(v)
    return out


def ecg_features_12lead(ecg, fs, lead_names, *, delineation=None, delineate_params=None,
                        global_intervals="global_points", detections=None, run_detectors=True, atrial_peaks=None,
                        atrial_activity=None, atrial_cycle_ms=None, p_absent_in_af_flutter=True, priors=None,
                        prior_pick="latest", rr_regular_tol_ms=DET.RR_CONSISTENT_MS,
                        pp_regular_tol_ms=DET.PP_CONSISTENT_MS, pr_constant_tol_ms=DET.PR_CONSTANT_MS,
                        pattern_max_period=DET.PATTERN_MAX_PERIOD, qrs_notch_min_dip_uv=None,
                        qrs_notch_min_peaks=DET.NOTCH_MIN_PEAKS, jpoint_dynamic_change_uv=None,
                        pta_transient_change_uv=None, p_configuration_amp_change_uv=None,
                        p_configuration_dur_change_ms=None, fuse_features=False, reference="12sl",
                        feature_calibration=None, gate_ms=40.0, fused_method="ours", wavedet="required",
                        return_info=False, ptf_monophasic="whole_p"):
    """The diagnostic measurement set of a 12-lead ECG as a flat dict of named features.

    Parameters
    ----------
    ecg : array_like or None
        The ECG, leads x samples, in uV (as ecg_delineate_12lead takes it). May be None when `delineation` is given
        and `fuse_features` is False.
    fs : float
        Sampling frequency (Hz).
    lead_names : sequence of str
        Lead names, one per row of `ecg` (I, II, III, aVR, aVL, aVF, V1-V6; other leads are measured too).
    delineation : dict, optional
        The output of oset.ecg.delineation.ecg_delineate_12lead on this ECG (its "leads", "avg_beat", "r_peaks"
        and "named_points" are read); default: delineated here.
    delineate_params : dict, optional
        Keyword arguments of ecg_delineate_12lead when it is run here (bayes_reference defaults to `reference`).
    global_intervals : {"global_points", "lead_extremes"}, default "global_points"
        The global intervals and the QRS loop: from the delineation's global points, or from the earliest onset and
        latest end over the twelve standard leads (module help).
    detections : dict, optional
        Detector outputs on this delineation, by key: "pacing" (oset.ecg.pacing.pacing_analysis_12lead),
        "quality" (oset.sqi.sqi_ecg_12lead), "atrial" (oset.ecg.rhythm.atrial_activity_12lead), "beats"
        (oset.ecg.beats.beat_classify_12lead), "rhythm" (oset.ecg.rhythm.rhythm_analysis_12lead), "p_morphology",
        "qrs_morphology", "st_t_morphology" (oset.ecg.morphology.ecg_morphology_{p, qrs, st_t}_12lead). A detector
        not given is run here when `run_detectors` is True and its inputs are at hand (module help).
    run_detectors : bool, default True
        Run the detectors not given in `detections`.
    atrial_peaks : array_like, optional
        Sample indexes (0-based, record axis) of every atrial event (P waves, conducted or not, or flutter or
        fibrillatory waves); default: the "p_waves" of the atrial detector, else the P onsets of the beats whose P
        wave the delineation found.
    atrial_activity : str, optional
        "discrete_p", "flutter", "fibrillation" or "none"; default: that of the atrial detector, else not known
        (read as discrete P waves).
    atrial_cycle_ms : float, optional
        The flutter or fibrillatory cycle length (ms), used with atrial_activity "flutter" or "fibrillation";
        default: that of the atrial detector.
    p_absent_in_af_flutter : bool, default True
        In fibrillation or flutter, the P points of the global points and of the leads' average beats are read as
        absent (their atrial waves stay in the atrial events).
    priors : sequence of dict, optional
        The features (outputs of this function) of earlier ECGs of the same patient, oldest first, for the serial
        features (module help).
    prior_pick : {"latest", "earliest"}, default "latest"
        The earlier ECG STJ_prior_uV is read from.
    rr_regular_tol_ms : float, default 120.0
        Tolerance (ms, >= 0) within which R-R intervals a whole number of pattern periods apart agree, for
        ventricular_rhythm. An OSET default, not a published threshold (module help).
    pp_regular_tol_ms : float, default 160.0
        The same tolerance (ms, >= 0) for the P-P intervals of atrial_rhythm. An OSET default (module help).
    pr_constant_tol_ms : float, default 40.0
        Largest range (ms, >= 0) of the per-beat PR intervals for PR_constant 1.0. An OSET default (one small
        square at 25 mm/s); constant PR is defined without a numeric tolerance (module help).
    pattern_max_period : int, default 4
        Longest repeating pattern (beats, >= 1) that ventricular_rhythm and atrial_rhythm read as
        "regularly_irregular" (4: up to quadrigeminy; 1: only "regular" or "irregular"). An OSET default.
    qrs_notch_min_dip_uv : float, optional
        Smallest turn back (uV) that separates two peaks of a QRS wave for QRS_notched; no default (module help).
    qrs_notch_min_peaks : int, default 2
        Fewest peaks (count, >= 2) of one QRS wave that make QRS_notched 1.0 (two: the least a notch makes).
    jpoint_dynamic_change_uv, pta_transient_change_uv, p_configuration_amp_change_uv : float, optional
        Smallest change (uV) over the ECGs of the J-point level (Jpoint_dynamic), of PTa_shift_uV (PTa_transient)
        and of P_amp_uV (P_configuration_change); no defaults.
    p_configuration_dur_change_ms : float, optional
        Smallest change (ms) of P_lead_dur_ms for P_configuration_change; no default.
    fuse_features : bool, default False
        Fuse PR, P duration, QRS duration and QT across the delineators of the feature calibration with
        fusion_blue (module help); needs `ecg`.
    reference : {"12sl", "cardiologists"}, default "12sl"
        The calibration reference of the point fusion of the delineation run here and of the feature fusion.
    feature_calibration : dict or str, optional
        A feature calibration (dict or JSON path; layout in the module help); default the shipped calibration
        of `reference`.
    gate_ms : float or None, default 40.0
        Outlier gate of the feature fusion (ms; None: no gate): a method farther than this from the median of the
        corrected intervals is left out. The default is the 40 ms gate of the point fusion
        (oset.ecg.delineation.ecg_delineate_fusion_bayes, ``gate_ms``), after the AHA's remark that a lead's QT more
        than 40 ms from the others may be in error (Rautaharju et al. 2009); the same gate for points and intervals,
        no derivation of its own.
    fused_method : str or None, default "ours"
        The method of the feature calibration whose intervals decide the wave's presence: an interval this method
        does not give is not fused (NaN), as in the point fusion, where the wave's presence is our delineator's
        ("ours", the name of ecg_delineate_12lead's per-beat median in the shipped calibrations). A name the
        calibration does not hold, or None, leaves no interval out for it.
    wavedet : {"required", "exclude"}, default "required"
        The wavedet-based methods (wavedet is the optional extra oset[wavedet], with its own terms) of the
        delineation run here (ecg_delineate_12lead's ``wavedet``; a "wavedet" in
        `delineate_params` takes precedence) and of the feature fusion. "required": they run, and without the extra
        the call stops with ModuleNotFoundError. "exclude": they are not run, even when installed; the fusions
        weight the methods left (weights recomputed over them, summing to 1, no NaN), a WavedetExcludedWarning is
        issued, and the results differ from those of the full fusions (module help).
    return_info : bool, default False
        Also return the info dict.
    ptf_monophasic : {"whole_p", "zero"}, default "whole_p"
        P_terminal_force_uVms (µV x ms), P_terminal_neg_amp_uV (µV) and P_terminal_neg_dur_ms (ms) of an entirely
        negative (monophasic inverted) P wave in V1. "whole_p": the whole wave is its terminal negative component
        (force = P depth x P duration: the negative portion that ends the wave). "zero": the three are 0, because no positive part precedes the negative one
        (the convention of the programs that report a terminal force for biphasic +/- P waves only, e.g. the
        Glasgow P_Term_V1 of PTB-XL+). A biphasic P wave is measured alike with both. Any other value raises
        ValueError.

    Returns
    -------
    features : dict
        {name: float, or str for a label}; per-lead features are named "<name>[<lead>]". Units are in the names:
        _ms (ms), _uV (uV), _uVms (uV x ms), _deg (degrees), _bpm (beats per minute), _pct (percent), _s (s),
        _count, _ratio (unitless, except VCG_QRS_spatial_velocity_mean_ratio in mV/s); flags and labels have no
        unit. Global: ventricular_rate_bpm,
        atrial_rate_bpm, RR_mean_ms, RR_sd_ms, RR_cv_ratio, RR_range_ms, RR_max_ms, RR_variation_pct, PP_mean_ms,
        PP_sd_ms, PP_cv_ratio, PP_range_ms, PP_variation_pct, atrial_per_RR_{mean, mode, min, max}_count,
        atrial_events_count, R_peaks_count, PR_interval_ms, P_dur_ms, QRS_dur_ms, QT_interval_ms,
        QTc_{bazett, fridericia, framingham, hodges}_ms, QRS_axis_deg, P_axis_deg, T_axis_deg, P_terminal_force_uVms,
        P_terminal_neg_amp_uV, P_terminal_neg_dur_ms (the terminal negative P component in V1: the last component
        of the P wave split at its onset level, when it is negative. Convention: for an entirely negative
        (monophasic inverted) P wave that component is the whole wave, so the force is the P depth x the P
        duration, not 0; some programs report a terminal force for biphasic +/- P waves only, which is
        ``ptf_monophasic="zero"``), and the eight
        VCG_QRS_* features. Per lead: Q, R, Rp (R'), S, Sp (S'), QS amplitudes (_amp_uV) and Q, R, S, Rp, QS
        durations (_dur_ms); R_peak_time_ms, R_initial_peak_time_ms, R1_peak_time_ms; QRS_net_uV, QRS_pp_uV;
        QS_complex, qR_pattern, rS_pattern, rsR_pattern; P_amp_uV, P_initial_pos_uV, P_lead_dur_ms; STJ_uV,
        STJ_depression_uV, STJ_iso_uV, STJ_PR_depression_uV, ST80_uV, ST_J40_uV, PTa_shift_uV; T_amp_uV,
        T_depth_uV, T_neg_depth_uV, U_amp_uV; ST_RR16_uV, ST_RR8_uV, QRS_lead_dur_ms, QRS_area_uVms, Sp_dur_ms,
        P_onset_amp_uV, P_signed_amp_uV, P_area_uVms, Pp_amp_uV, Pp_dur_ms, Pp_area_uVms, T_area_uVms, Tp_amp_uV,
        Tp_dur_ms (the 12SL measurement matrix; global: T_axis_deg); and the features of the detectors, the beats and earlier ECGs listed
        in the module help. Flags are 1.0 or 0.0, labels str or None. Missing values: module help.
    info : dict
        With return_info: "delineation" (the delineation used), "global_intervals", "atrial_peaks" (the events
        used), "detections" (the detector outputs used), and with fuse_features "fusion" ({"reference",
        "values": {method: {interval: ms}}, "failed", "excluded" (the wavedet-based methods left out),
        "weights": {interval: {method: weight}}, "variance": {interval: ms^2}, "unfused": {interval: ms}}).

    Raises
    ------
    ValueError
        An unknown option, fuse_features without `ecg`, a rhythm tolerance or pattern length out of range, or a
        calibration that does not follow the layout.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    if global_intervals not in GLOBAL_INTERVALS:
        raise ValueError(f"global_intervals: {global_intervals!r} is not one of {GLOBAL_INTERVALS}")
    if reference not in REFERENCES and feature_calibration is None:
        raise ValueError(f"reference: {reference!r} is not one of {REFERENCES}")
    if not isinstance(fs, numbers.Real) or isinstance(fs, bool) or not (np.isfinite(fs) and fs > 0):
        raise ValueError(f"fs: {fs!r} is not a finite positive number")
    if wavedet not in ("required", "exclude"):
        raise ValueError(f"wavedet: {wavedet!r} is not 'required' or 'exclude'")
    if ptf_monophasic not in ("whole_p", "zero"):
        raise ValueError(f"ptf_monophasic: {ptf_monophasic!r} is not 'whole_p' or 'zero'")
    if fuse_features and ecg is None:
        raise ValueError("fuse_features needs the ECG (every method of the calibration is run on it)")
    if delineation is None and ecg is None:
        raise ValueError("ecg or delineation is needed")
    limits = _rhythm_limits(rr_regular_tol_ms, pp_regular_tol_ms, pr_constant_tol_ms, pattern_max_period,
                            qrs_notch_min_peaks)
    fs = float(fs)
    # Delineation of the record (the default: the point fusion calibrated to `reference`).
    if delineation is None:
        from oset.ecg.delineation.ecg_delineate_12lead import ecg_delineate_12lead
        kw = {"bayes_reference": reference, "wavedet": wavedet, **(delineate_params or {})}
        delineation = ecg_delineate_12lead(ecg, fs, lead_names, **kw)
    leads = [str(n) for n in delineation["leads"]]
    avg = np.asarray(delineation["avg_beat"], dtype=float)
    named = delineation["named_points"]
    lead_pts = [_points(d) for d in named.get("leads", [])]
    # Per-lead points that do not match the leads are unusable: every lead is then read as not delineated.
    if len(lead_pts) != len(leads):
        lead_pts = [_points({})] * len(leads)
    g = _points(named.get("global", {}))
    by_lead = dict(zip(leads, lead_pts))
    std = [ld for ld in STANDARD_LEADS if ld in by_lead]
    f = {}

    # The detectors on the delineation (pacing, quality, atrial activity, beat classes, rhythm, morphology).
    det = DET.run_detectors(ecg, fs, lead_names, delineation, detections, run_detectors)
    atrial = det.get("atrial")
    if atrial is not None:
        atrial_peaks = atrial["p_waves"] if atrial_peaks is None else atrial_peaks
        atrial_activity = atrial["atrial_activity"] if atrial_activity is None else atrial_activity
        atrial_cycle_ms = atrial["atrial_cycle_ms"] if atrial_cycle_ms is None else atrial_cycle_ms
    # No P wave in fibrillation or flutter: the P points of the average beats are absent.
    if p_absent_in_af_flutter and atrial_activity in FIBRILLATORY:
        for pts in [g, *lead_pts]:
            for k in ("Pon", "P", "Poff"):
                pts[k] = None

    # Rhythm: the R peaks and the atrial events (by default those of the atrial detector, else the beats' P onsets).
    r_peaks = np.asarray(delineation.get("r_peaks", []), dtype=float)
    if atrial_peaks is None:
        beats = [_points(b) for b in named.get("beats", [])]
        atrial_peaks = [b["Pon"] for b in beats if _has(b["Pon"])]
    rr = _rhythm(f, r_peaks if r_peaks.size else None, atrial_peaks, fs, atrial_activity, atrial_cycle_ms)
    f["atrial_activity"] = None if atrial_activity is None else str(atrial_activity)
    f["atrial_cycle_ms"] = (float(atrial_cycle_ms) if atrial_activity in FIBRILLATORY and atrial_cycle_ms is not None
                            else NAN)

    # Global intervals: the delineation's global points, or the extremes over the standard leads.
    if global_intervals == "global_points":
        pon, poff, qon, qoff, toff = g["Pon"], g["Poff"], g["QRSon"], g["QRSoff"], g["Toff"]
        q_on_first = qon
    else:
        col = {k: [by_lead[ld][k] for ld in std] for k in ("Pon", "Poff", "QRSon", "QRSoff", "Toff")}
        pon, poff = _extreme(col["Pon"], False), _extreme(col["Poff"], True)
        qon, qoff = _extreme(col["QRSon"], False), _extreme(col["QRSoff"], True)
        toff = _extreme(col["Toff"], True, skip_nm=True)
        q_on_first = qon
    if not std:
        pon = poff = qon = qoff = toff = q_on_first = NAN
    f["PR_interval_ms"] = _duration(fs, pon, q_on_first)
    f["P_dur_ms"] = _duration(fs, pon, poff)
    f["QRS_dur_ms"] = _duration(fs, qon, qoff)
    f["QT_interval_ms"] = _duration(fs, qon, toff)

    # Per lead: QRS waves, P wave, ST segment, T and U waves.
    splits = {}
    rr_mean = f["RR_mean_ms"]
    tp_start = _tp_start(g, std, by_lead, rr_mean, fs)
    for i, ld in enumerate(leads):
        x = avg[i]
        p = lead_pts[i]
        qrs, pw = _qrs_features(f, ld, x, fs, p), _p_features(f, ld, x, fs, p)
        _repolarization(f, ld, x, fs, p, tp_start)
        splits[ld] = (qrs, pw, _lead_measurements(f, ld, x, fs, p, rr_mean, qrs))

    # Frontal axes from the net QRS, P and T deflections of I and aVF.
    f["QRS_axis_deg"] = _axis(splits, 0)
    f["P_axis_deg"] = _axis(splits, 1)
    f["T_axis_deg"] = _axis(splits, 2)
    # The terminal negative P component in V1: depth x duration, depth, duration; 0 when the P wave ends positive.
    _p_terminal(f, splits.get("V1"), ptf_monophasic)
    # VCG of the QRS loop between the global QRS onset and end.
    _vcg(f, avg, leads, fs, qon, qoff)
    # The detectors' features; the beats, their classes and the atrial events; earlier ECGs.
    DET.passthrough(f, det, leads)
    f["QRS_dur_noJ_ms"] = DET.qrs_dur_no_j(f, by_lead, fs)
    rec = _beat_record(delineation, det, r_peaks, atrial_peaks, atrial_activity, g, ecg)
    DET.beat_features(f, rec, splits, avg, leads, by_lead, fs, qrs_notch_min_dip_uv, limits)
    DET.serial_features(f, priors, prior_pick, {"jpoint": jpoint_dynamic_change_uv, "pta": pta_transient_change_uv,
                                                "p_amp": p_configuration_amp_change_uv,
                                                "p_dur": p_configuration_dur_change_ms})

    # Fused intervals replace the four global intervals; QTc follows the QT.
    info = {"delineation": delineation, "global_intervals": global_intervals,
            "atrial_peaks": None if atrial_peaks is None else np.asarray(atrial_peaks, dtype=float),
            "detections": det}
    if fuse_features:
        cal = _load_feature_calibration(feature_calibration, reference)
        fused, finfo = _fuse(ecg, fs, lead_names, cal, gate_ms, fused_method, wavedet)
        finfo["reference"] = cal.get("reference")
        finfo["unfused"] = {q: f[q] for q in FUSED_INTERVALS}
        f.update(fused)
        info["fusion"] = finfo
    for method in QTC_METHODS:
        f[f"QTc_{method}_ms"] = float(qt_correction(f["QT_interval_ms"], rr["rr_mean"], method))
    return (f, info) if return_info else f


def _beat_record(delineation, det, r_peaks, atrial_peaks, atrial_activity, g, ecg):
    """The beats as the beat features read them: R peaks, per-beat points (delineator names, record axis; NaN for a
    point not delineated, None for an absent one), classes, dominance, atrial events, record length, global points."""
    named = delineation["named_points"]
    pts = [{k: (None if v is None else float(v)) for k, v in b.items()} for b in named.get("beats", [])]
    beats = det.get("beats")
    classes = None if beats is None or any(c is None for c in beats["beat_class"]) else list(beats["beat_class"])
    normal = [bool(v) for v in delineation["dominant"]] if "dominant" in delineation else None
    if "ecg_filtered" in delineation:
        n_samples = np.shape(delineation["ecg_filtered"])[1]
    else:
        n_samples = np.shape(ecg)[1] if ecg is not None else 0
    p = None if atrial_peaks is None else [float(v) for v in np.asarray(atrial_peaks, dtype=float).ravel()]
    r = [float(v) for v in r_peaks]
    if len(pts) != len(r):
        pts = [{}] * len(r)
    return {"r": r, "points": pts, "classes": classes if classes is None or len(classes) == len(r) else None,
            "normal": normal if normal is None or len(normal) == len(r) else None, "p_waves": p,
            "activity": atrial_activity, "n_samples": n_samples, "global": g}


def _tp_start(g, std, by_lead, rr_mean, fs):
    """Start of the TP segment on the average beat's axis (samples): the end of the previous beat's repolarization,
    the latest of the global T end (else the latest T end over the standard leads) and any standard lead's U end,
    minus the mean RR interval; at least the first sample. NaN without a T end or a mean RR."""
    t_end = g["Toff"]
    if not _has(t_end):
        t_end = _extreme([by_lead[ld]["Toff"] for ld in std], True, skip_nm=True)
    if not _has(t_end) or not np.isfinite(rr_mean):
        return NAN
    u_end = _extreme([by_lead[ld]["Uoff"] for ld in std], True, skip_nm=True)
    end = max(t_end, u_end) if _has(u_end) else t_end
    return max(0.0, end - rr_mean * fs / MS_PER_S)


def _axis(splits, which):
    """Frontal axis (deg) of the net deflections of I and aVF (which: 0 QRS, 1 P, 2 T)."""
    if "I" not in splits or "aVF" not in splits:
        return NAN
    a, b = _net(*splits["I"][which]), _net(*splits["aVF"][which])
    if math.isnan(a) or math.isnan(b):
        return NAN
    return float(ecg_frontal_axis(a, b))


def _p_terminal(f, split, monophasic="whole_p"):
    """Terminal negative P component of one lead (V1): its depth x duration (P terminal force), depth and duration
    from the last wave of the P split; 0 when the P wave ends positive or is absent (the size of an absent wave),
    NaN when the P wave was not measured (not delineated, outside the beat, or no V1). Convention: the last wave of
    an entirely negative (monophasic) P wave is the whole wave, so its force is the P depth x the P duration
    (`monophasic` "whole_p"); with "zero" the three are 0 for such a wave (no positive part before the negative one)."""
    keys = ("P_terminal_force_uVms", "P_terminal_neg_amp_uV", "P_terminal_neg_dur_ms")
    st, w = split[1] if split is not None else ("nm", None)
    # Missing-value rule of the module: an absent P wave has no terminal component (0), a P wave not measured is NaN.
    if st != "ok":
        for k in keys:
            f[k] = 0.0 if st == "absent" else NAN
        return
    last = _pick(w, "last")
    if last is None or w["sign"][last] > 0 or (monophasic == "zero" and not np.any(np.asarray(w["sign"]) > 0)):
        for k in keys:
            f[k] = 0.0
        return
    amp, dur = abs(float(w["amp"][last])), float(w["dur"][last])
    f["P_terminal_force_uVms"] = amp * dur
    f["P_terminal_neg_amp_uV"] = amp
    f["P_terminal_neg_dur_ms"] = dur
