function [f, info] = ecg_features_12lead(ecg, fs, lead_names, opts)
% ecg_features_12lead - The diagnostic measurement set of a 12-lead ECG as a struct of named features: rate and rhythm, global intervals and QTc, frontal axes, the QRS waves, P wave, ST segment and T wave of every lead, and the QRS loop of the vectorcardiogram.
%
%   The record is delineated by ecg_delineate_12lead (its default: the Bayesian
%   fusion of several delineators, calibrated to reference), and every feature is
%   measured on the average beat of each lead with the fixed conventions below, so
%   that the same definitions hold for every record. MATLAB port of the Python
%   oset.ecg.features.ecg_features_12lead (same options, defaults, features, units
%   and missing values; its help has the same text).
%
%   Feature names: a Python key is a field of f named by
%   matlab.lang.makeValidName: a global feature keeps its name (e.g.
%   f.QRS_dur_ms); a per-lead feature "<name>[<lead>]" is the field
%   <name>_<lead>_ (e.g. "STJ_uV[V2]" is f.STJ_uV_V2_, "ST_morphology[V1_ICS3]"
%   f.ST_morphology_V1_ICS3_), the mapping the Python reference replays use
%   (test_python_reference). Features of earlier ECGs (priors) are read by the
%   same field names. A number is a double, NaN when it cannot be measured; a flag
%   is 1 or 0 (NaN when it cannot be decided); a label is a char vector, [] when it
%   cannot be decided (Python None).
%
%   Conventions:
%   - Amplitudes in uV against the level of the lead at its own QRS onset (P
%     waves against the level at P onset); depths (Q, S, S', QS, J-point and T
%     depressions) are magnitudes, 0 when the deflection is not negative.
%   - The QRS of a lead is split into Q, R, S, R', S' at the crossings of that
%     level, a deflection counting as a wave when it is at least 20 uV and 6 ms
%     (the CSE smallest wave, Kligfield et al. 2007, p. 5); a last wave that does
%     not turn back by 20 uV from the J level is the signal running into a
%     deviated J point, not a wave (ecg_qrs_wave_labels). A QRS of one negative
%     deflection is QS: Q and S are 0 there and its depth is QS_amp_uV. R and R',
%     S and S', P and P' are distinct waves with distinct features.
%   - Global intervals (global_intervals): 'global_points' (default) reads the
%     global points of the delineation (the fused points by default);
%     'lead_extremes' takes the earliest onset and the latest end over the twelve
%     standard leads the record has (Kligfield et al. 2007, p. 6), leads without
%     the wave left out, the T end of a lead whose T wave was not delineated left
%     out of the QT. PR runs from P onset to QRS onset, QT from QRS onset to T end;
%     QTc uses the mean RR interval of the record.
%   - Frontal axes (QRS, P and T) from the net deflections (largest positive plus
%     largest negative wave of the QRS, P and T splits) of I and aVF, with aVF
%     scaled by 2 / sqrt(3) (ecg_frontal_axis), in (-180, 180].
%   - The J point of a lead is its QRS end. The isoelectric line of STJ_iso_uV is
%     the mean of the PQ segment (P end to QRS onset) and of the TP segment: from
%     the end of the previous beat's repolarization, placed on the average beat's
%     axis as the latest of the global T end and any lead's U end minus the mean
%     RR interval, to the lead's P onset (Antzelevitch et al. 2016, p. 9: "the
%     isoelectric line (PQ and TP segments excluding U waves)").
%   - VCG: X, Y, Z estimated from I, II, V1-V6 by the Kors matrix (Kors et al.
%     1990), every lead taken against its value at the global QRS onset, the QRS
%     loop from the global QRS onset to its end (by global_intervals); the spatial
%     magnitude is (x^2 + y^2 + z^2)^(1/2) and the spatial velocity
%     |dx| + |dy| + |dz| per second (Kligfield et al. 2007, p. 6); angles in
%     (-180, 180]: frontal atan2(Y, X) (0 left, +90 inferior), horizontal
%     atan2(Z, X) (0 left, +90 posterior).
%   - Rhythm from the R peaks and the atrial events (atrial_peaks; by default the
%     P onsets of the beats whose P wave the delineation found): rates are
%     60000 / the mean interval. A discrete P wave that the delineation missed
%     leaves a P-P interval spanning two or more atrial cycles; an interval of at
%     least 1.5 times the lower median P-P is counted as round(interval / median)
%     cycles, so the atrial rate is 60000 / the mean cycle. In fibrillation or
%     flutter (atrial_activity) with atrial_cycle_ms given, the atrial rate is
%     60000 / that cycle.
%   - The measurements of the GE 12SL measurement matrix (GE HealthCare,
%     Marquette 12SL ECG Analysis Program, Physician Guide, 2056246-007 Rev 2,
%     12SL v24, pp. 32-33 and 159-160; the PTB-XL+ 12SL features, Strodthoff et
%     al. 2023) that the features above lack, per lead: ST_RR16_uV and ST_RR8_uV,
%     the ST level at the J point plus 1/16 and 1/8 of the mean RR interval
%     (12SL's STM and STE), against the level at QRS onset; QRS_lead_dur_ms, the
%     lead's QRS onset to QRS end; QRS_area_uVms, the signed (net) area of the
%     lead's QRS against the level at QRS onset (uV x ms); Sp_dur_ms, the duration
%     of S'; P_onset_amp_uV, the signal at the lead's P onset against the level at
%     QRS onset (NaN without a P onset, absent or not delineated);
%     P_signed_amp_uV, P_area_uVms (the first P wave: 12SL's P) and Pp_amp_uV,
%     Pp_dur_ms, Pp_area_uVms (the second: P'), signed, against the line from P
%     onset to P end (12SL's P baseline, so that PR-segment depression or a P wave
%     on the preceding T does not enter the amplitudes); T_area_uVms (the first T
%     wave) and Tp_amp_uV, Tp_dur_ms (the second: T'), signed, against the level
%     at QRS onset (12SL's reference of the QRS, ST and T amplitudes), between T
%     onset (else the J point) and T end. Global: T_axis_deg, the frontal T axis
%     from the net T deflections of I and aVF (as the QRS and P axes). The waves
%     are split at the crossings of the reference with the CSE smallest wave above
%     (12SL counts a wave of at least 160 uV x ms instead; 12SL v24 p. 159), so a
%     small notch that 12SL merges may count here as a P' or T'. P_amp_uV is
%     unchanged (the largest upright P component against the P-onset level);
%     P_signed_amp_uV is the first component with its sign, against the 12SL P
%     baseline. A component the wave does not have (P' of a monophasic P) is 0.
%
%   Detectors (detections, run_detectors): the 12-lead detectors are run on the
%   delineation in the order pacing_analysis_12lead, sqi_ecg_12lead (these two
%   need ecg), atrial_activity_12lead, beat_classify_12lead (needs ecg),
%   rhythm_analysis_12lead (needs the beat classes) and ecg_morphology_p_12lead,
%   ecg_morphology_qrs_12lead, ecg_morphology_st_t_12lead, each taking the outputs
%   of the earlier ones; a detector given in detections is used as given. The
%   detectors read the whole output of ecg_delineate_12lead (ecg_filtered,
%   dominant, beat_labels, beat_lags, cluster_corr): with a reduced delineation
%   only the given detectors are used, and the features of a detector that is
%   neither given nor run are NaN ([] for a label).
%   - Passed through: atrial_activity and atrial_cycle_ms (the options, else the
%     atrial detector), P_waves, edge_beat_p_unobserved, RV_paced_rhythm,
%     P_notch_interval_ms, P_terminal_axis_deg, QRS_equiphasic,
%     tall_biphasic_RS_several_leads, QRS_bizarre, TU_fusion, U_prominent,
%     secondary_STT_changes, rhythm, sinus_origin, av_conduction,
%     AV_dissociation, PVC_morphology, V_run_morphology, short_coupled_PVC,
%     chaotic_deflections, chaotic_ventricular_activity,
%     paroxysmal_onset_or_termination, T_wave_alternans, blocked_APC_count; per
%     lead: delta_wave, prominent_R, broad_S, monophasic_R,
%     R_broad_notched_slurred, epsilon_wave (V1-V3), J_wave_kind, Jp_amp_uV,
%     ST_shape, ST_morphology (V1-V3 and their high positions), ST_after_J_shape,
%     ST_convex, T_biphasic, T_notched, T_prominent, T_symmetrical.
%     QRS_dur_noJ_ms is the longest lead QRS duration over the standard leads
%     whose J_wave_kind is 'none'.
%   - From the beats (their classes, the delineation's dominant beats, the
%     per-beat points and the atrial events): the per-beat PR
%     (PR_beats_median_ms, PR_beats_range_ms, PR_change_at_block_ms,
%     PR_shortening_at_block_ms), the P-to-R ranges (P_to_R_range_ms,
%     P_to_R_conducted_range_ms), RP_interval_ms and P_to_next_R_ms; the counts
%     of premature (APC, JPC, VPC, VPC_per_10s) and escape beats (junctional,
%     ventricular), non_premature_QRS_rate_bpm, ventricular_paced_pct and
%     paced_pct; the ventricular runs (VPC_pairs_count, VPC_longest_run_count,
%     VPC_run_rate_bpm, VPC_run_duration_s) and the bigeminal and trigeminal VPC
%     cycles; the patterns P_QRS_ratio, ventricular_rhythm and atrial_rhythm
%     ('regular', 'regularly_irregular' or 'irregular': intervals that agree
%     within rr_regular_tol_ms (R-R, default 120 ms) and pp_regular_tol_ms (P-P,
%     default 160 ms) repeat with period 1, or with a period of 2 to
%     pattern_max_period (default 4) seen at least twice; atrial_rhythm is [] in
%     flutter or fibrillation), PR_constant (per-beat PR within
%     pr_constant_tol_ms, default 40 ms), P_before_each_QRS (a first beat whose P
%     wave would start before the record is left out), QRS_after_each_P,
%     PR_lengthens_until_dropped_QRS and QRS_complexes_present; premature_beat
%     and escape_beat, with the first such beat's P wave (_P: 'none' when it has
%     none, else [], as no detector gives the kind of P wave) and QRS duration
%     (_QRS_dur_ms), and premature_beat_QRS_bizarre (the first premature beat is
%     not of the dominant cluster); short_coupled_PVC_R_on_T (1 when a VPC's R
%     peak falls between the QRS end and the T peak of the conducted beat before
%     it, else NaN: a 10-s record cannot exclude it); and QRS_notched (a QRS wave
%     of a standard lead with qrs_notch_min_peaks (default two) or more peaks
%     separated by a turn back of at least qrs_notch_min_dip_uv; without that
%     limit 0 when no wave changes direction, else NaN). The defaults of these
%     tolerances and pattern lengths are OSET choices, kept from the
%     ecg-diagnosis code, not published thresholds: teaching texts draw the line
%     of sinus arrhythmia at a P-P variation of either 0.12 s or 0.16 s (the
%     defaults use 120 ms for R-R and 160 ms for P-P); the definitions of a
%     constant PR interval give no numeric tolerance (Barold and Herweg 2024), and
%     40 ms is one small square at 25 mm/s; 4 beats reaches quadrigeminy; two
%     peaks are the least a notch makes.
%   - From earlier ECGs (priors, oldest first; the serial features are NaN
%     without them): STJ_prior_uV of V2 and V3 (from the ECG prior_pick names),
%     Jpoint_dynamic per lead (the STJ_uV of this and the earlier ECGs spans at
%     least jpoint_dynamic_change_uv), PTa_transient (PTa_shift_uV spans at least
%     pta_transient_change_uv in some lead) and P_configuration_change (P_amp_uV
%     or P_lead_dur_ms spans at least its limit in some lead). The limits have no
%     defaults: a flag whose limit is not given is NaN. Flags combine by
%     three-valued logic (a true part makes "any" true even when other parts are
%     NaN).
%
%   Not computed here: the entries of the ecg-diagnosis neutral layer that no
%   detector records (they stay absent from f), and those that need data outside
%   the ECG (low_HR_for_age, QTc_recovery4_ms, recording_condition).
%
%   Fused features (fuse_features=true, off by default): the four global
%   intervals (PR, P duration, QRS duration, QT; QTc follows the QT) are each
%   estimated by every delineator of the feature calibration (our delineator,
%   wavedet and the third configurations of the point fusion, each run on the
%   record with its calibrated parameters, the interval read from its global
%   points) and fused directly with fusion_blue: each method's interval is
%   corrected by its training bias and the corrected intervals are combined with
%   the non-negative minimum-variance weights of their training error covariance,
%   a method farther than gate_ms from the median of the corrected intervals left
%   out. An interval is fused only when fused_method (default 'ours', our
%   delineator) gives it (the presence of the wave is that method's). A feature
%   calibration is a struct (or its JSON file) with schema_version (1),
%   reference, methods ({method name: its parameters fiducial_source, delineator,
%   wavedet_params, avg_kind, the options fiducial_source, delineator_params,
%   wavedet_params and avg_kind of ecg_delineate_12lead}; a method name that is
%   not a MATLAB name is the field of matlab.lang.makeValidName, 'third:C_std8'
%   -> third_C_std8, as jsondecode reads it) and quantities ({interval name: a
%   calibration of fusion_blue_fit over those methods, fitted on the errors in ms
%   of each method's interval against the reference}). With feature_calibration
%   [], the shipped calibration of reference is used
%   (python/src/oset/data/ecg_features_12lead_fusion_<reference>.json; see
%   python/src/oset/data/README.md), fitted on training records only: '12sl'
%   against GE 12SL's global intervals on 400 PTB-XL records (PTB-XL+),
%   'cardiologists' against the cardiologists' marks of the LUDB and QTDB tuning
%   halves (LUDB at 500 Hz, the earliest onset and latest end over the leads;
%   QTDB at 250 Hz, annotator q1c). The two readings are compared on records used
%   for neither calibration by the benchmark benchmarks/ecg-fiducial-points/
%   features_fusion.
%
%   Without wavedet (wavedet): wavedet is an optional package with its own terms
%   (see third_party/README.md), kept in third_party/wavedet. The default
%   delineation (the point fusion) and the feature fusion include wavedet-based
%   methods (the feature calibrations: wavedet and, for 'cardiologists',
%   third:E_wd_Kron). With wavedet='required' (default) a missing package stops
%   with OSET:missingDependency, whose message names the package and the option.
%   wavedet='exclude' leaves them out, even when present (the result is the same
%   on every install): it is passed to the delineation run here (see
%   ecg_delineate_12lead) and, with fuse_features, the wavedet-based methods of
%   the feature calibration are not run; each interval is fused from the methods
%   left with the calibration restricted to them (fusion_blue recomputes the
%   non-negative minimum-variance weights over the methods present, so they sum
%   to 1 again and no NaN enters). The warning OSET:wavedetExcluded is issued by
%   each fusion that leaves methods out, the methods are listed in
%   info.fusion.excluded, and the results differ from those of the full fusions.
%
%   Missing values: a number that cannot be measured is NaN (a wave or point not
%   delineated, a lead outside the average beat, a segment that does not exist);
%   a size of a wave that is absent is 0; an interval to or from an absent point
%   is NaN. Flags are 1 or 0, NaN when they cannot be decided (QS_complex,
%   qR_pattern, rS_pattern and rsR_pattern: when the QRS of the lead was not
%   delineated); a label is a char vector, [] when it cannot be decided.
%
% Syntax:
%   f = ecg_features_12lead(ecg, fs, lead_names)                      % delineates with ecg_delineate_12lead
%   f = ecg_features_12lead([], fs, lead_names, delineation=out)      % from a delineation already made
%   [f, info] = ecg_features_12lead(ecg, fs, lead_names, fuse_features=true)
%
% Inputs:
%   ecg: The ECG, leads x samples, in uV (as ecg_delineate_12lead takes it); may
%       be [] when delineation is given and fuse_features is false
%   fs: Sampling frequency (Hz; a finite positive number, not necessarily an
%       integer)
%   lead_names: Lead names, one per row of ecg (cell array or string array; I,
%       II, III, aVR, aVL, aVF, V1-V6; other leads are measured too)
%   Name-Value options:
%   delineation: The output of ecg_delineate_12lead on this ECG (its leads,
%       avg_beat, r_peaks and named_points are read; 1-based samples); default
%       []: delineated here
%   delineate_params: Struct of options of ecg_delineate_12lead when it is run
%       here (bayes_reference defaults to reference); default []
%   global_intervals: 'global_points' (default) or 'lead_extremes': the global
%       intervals and the QRS loop from the delineation's global points, or from
%       the earliest onset and latest end over the twelve standard leads
%   detections: Struct of detector outputs on this delineation, by field:
%       pacing (pacing_analysis_12lead), quality (sqi_ecg_12lead), atrial
%       (atrial_activity_12lead), beats (beat_classify_12lead), rhythm
%       (rhythm_analysis_12lead), p_morphology, qrs_morphology, st_t_morphology
%       (ecg_morphology_p_12lead, ecg_morphology_qrs_12lead,
%       ecg_morphology_st_t_12lead). A detector not given is run here when
%       run_detectors is true and its inputs are at hand; default []
%   run_detectors: Run the detectors not given in detections (default true)
%   atrial_peaks: Sample indexes (1-based, record axis) of every atrial event
%       (P waves, conducted or not, or flutter or fibrillatory waves), any
%       orientation; default [] (not given): the p_waves of the atrial detector,
%       else the P onsets of the beats whose P wave the delineation found
%   atrial_activity: 'discrete_p', 'flutter', 'fibrillation' or 'none'; default
%       []: that of the atrial detector, else not known (read as discrete P
%       waves)
%   atrial_cycle_ms: The flutter or fibrillatory cycle length (ms), used with
%       atrial_activity 'flutter' or 'fibrillation'; default []: that of the
%       atrial detector
%   p_absent_in_af_flutter: In fibrillation or flutter, the P points of the
%       global points and of the leads' average beats are read as absent (their
%       atrial waves stay in the atrial events); default true
%   priors: The features (outputs of this function) of earlier ECGs of the same
%       patient, oldest first (cell array of structs, or a struct array), for the
%       serial features; default []
%   prior_pick: 'latest' (default) or 'earliest': the earlier ECG STJ_prior_uV
%       is read from
%   rr_regular_tol_ms: Tolerance (ms, >= 0) within which R-R intervals a whole
%       number of pattern periods apart agree, for ventricular_rhythm (default
%       120; an OSET default, not a published threshold)
%   pp_regular_tol_ms: The same tolerance (ms, >= 0) for the P-P intervals of
%       atrial_rhythm (default 160; an OSET default)
%   pr_constant_tol_ms: Largest range (ms, >= 0) of the per-beat PR intervals
%       for PR_constant 1 (default 40; an OSET default, one small square at
%       25 mm/s; constant PR is defined without a numeric tolerance)
%   pattern_max_period: Longest repeating pattern (beats, an integer >= 1) that
%       ventricular_rhythm and atrial_rhythm read as 'regularly_irregular'
%       (default 4: up to quadrigeminy; 1: only 'regular' or 'irregular'; an OSET
%       default)
%   qrs_notch_min_dip_uv: Smallest turn back (uV) that separates two peaks of a
%       QRS wave for QRS_notched; no default ([])
%   qrs_notch_min_peaks: Fewest peaks (count, an integer >= 2) of one QRS wave
%       that make QRS_notched 1 (default 2: the least a notch makes)
%   jpoint_dynamic_change_uv, pta_transient_change_uv,
%   p_configuration_amp_change_uv: Smallest change (uV) over the ECGs of the
%       J-point level (Jpoint_dynamic), of PTa_shift_uV (PTa_transient) and of
%       P_amp_uV (P_configuration_change); no defaults ([])
%   p_configuration_dur_change_ms: Smallest change (ms) of P_lead_dur_ms for
%       P_configuration_change; no default ([])
%   fuse_features: Fuse PR, P duration, QRS duration and QT across the
%       delineators of the feature calibration with fusion_blue (see above);
%       needs ecg; default false
%   reference: '12sl' (default) or 'cardiologists': the calibration reference of the
%       point fusion of the delineation run here and of the feature fusion
%   feature_calibration: A feature calibration (struct or JSON path; layout
%       above); default [] for the shipped calibration of reference
%   gate_ms: Outlier gate of the feature fusion (ms; [] for no gate; default 40):
%       a method farther than this from the median of the corrected intervals is
%       left out. The default is the 40 ms gate of the point fusion
%       (ecg_delineate_fusion_bayes, gate_ms), after the AHA's remark that a
%       lead's QT more than 40 ms from the others may be in error (Rautaharju et
%       al. 2009); the same gate for points and intervals, no derivation of its
%       own
%   fused_method: The method of the feature calibration whose intervals decide
%       the wave's presence: an interval this method does not give is not fused
%       (NaN), as in the point fusion, where the wave's presence is our
%       delineator's ('ours', the default: the name of ecg_delineate_12lead's
%       per-beat median in the shipped calibrations). A name the calibration does
%       not hold, or [], leaves no interval out for it
%   wavedet: 'required' (default) or 'exclude': the wavedet-based methods of the
%       delineation run here (ecg_delineate_12lead's wavedet; a wavedet field of
%       delineate_params takes precedence) and of the feature fusion (see above)
%   return_info: Accepted for the Python signature (Python returns the info dict
%       only with return_info=True); here info is the second output whenever it
%       is requested, so the option changes nothing (default false)
%   ptf_monophasic: 'whole_p' (default) or 'zero': P_terminal_force_uVms
%       (uV x ms), P_terminal_neg_amp_uV (uV) and P_terminal_neg_dur_ms (ms) of
%       an entirely negative (monophasic inverted) P wave in V1. 'whole_p': the
%       whole wave is its terminal negative component (force = P depth x P
%       duration: the negative portion that ends the wave). 'zero': the three are 0,
%       because no positive part precedes the negative one (the convention of
%       the programs that report a terminal force for biphasic +/- P waves
%       only, e.g. the Glasgow P_Term_V1 of PTB-XL+). A biphasic P wave is
%       measured alike with both. Any other value is an error
%       (ecg_features_12lead:input)
%
% Outputs:
%   f: Struct of the features (see the field names above). Units are in the
%       names: _ms (ms), _uV (uV), _uVms (uV x ms), _deg (degrees), _bpm (beats
%       per minute), _pct (percent), _s (s), _count, _ratio (unitless, except
%       VCG_QRS_spatial_velocity_mean_ratio in mV/s); flags and labels have no
%       unit. Global: ventricular_rate_bpm, atrial_rate_bpm, RR_mean_ms,
%       RR_sd_ms, RR_cv_ratio, RR_range_ms, RR_max_ms, RR_variation_pct,
%       PP_mean_ms, PP_sd_ms, PP_cv_ratio, PP_range_ms, PP_variation_pct,
%       atrial_per_RR_{mean, mode, min, max}_count, atrial_events_count,
%       R_peaks_count, PR_interval_ms, P_dur_ms, QRS_dur_ms, QT_interval_ms,
%       QTc_{bazett, fridericia, framingham, hodges}_ms, QRS_axis_deg,
%       P_axis_deg, T_axis_deg, P_terminal_force_uVms, P_terminal_neg_amp_uV,
%       P_terminal_neg_dur_ms (the terminal negative P component in V1: the last
%       component of the P wave split at its onset level, when it is negative.
%       Convention: for an entirely negative (monophasic inverted) P wave that
%       component is the whole wave, so the force is the P depth x the P
%       duration, not 0; some programs report a terminal force for biphasic +/-
%       P waves only, which is ptf_monophasic='zero'), and the
%       eight VCG_QRS_* features. Per lead: Q, R, Rp (R'), S, Sp (S'), QS
%       amplitudes (_amp_uV) and Q, R, S, Rp, QS durations (_dur_ms);
%       R_peak_time_ms, R_initial_peak_time_ms, R1_peak_time_ms; QRS_net_uV,
%       QRS_pp_uV; QS_complex, qR_pattern, rS_pattern, rsR_pattern; P_amp_uV,
%       P_initial_pos_uV, P_lead_dur_ms; STJ_uV, STJ_depression_uV, STJ_iso_uV,
%       STJ_PR_depression_uV, ST80_uV, ST_J40_uV, PTa_shift_uV; T_amp_uV,
%       T_depth_uV, T_neg_depth_uV, U_amp_uV; ST_RR16_uV, ST_RR8_uV,
%       QRS_lead_dur_ms, QRS_area_uVms, Sp_dur_ms, P_onset_amp_uV,
%       P_signed_amp_uV, P_area_uVms, Pp_amp_uV, Pp_dur_ms, Pp_area_uVms,
%       T_area_uVms, Tp_amp_uV, Tp_dur_ms (the 12SL measurement matrix); and the
%       features of the detectors, the beats and earlier ECGs listed above
%   info: Struct: delineation (the delineation used), global_intervals,
%       atrial_peaks (the events used, 1-based; [] when none were given or
%       found), detections (the detector outputs used), and with fuse_features
%       fusion (reference, values {method: {interval: ms}}, failed {method: error
%       text}, excluded (cell array of the wavedet-based methods left out),
%       weights {interval: {method: weight}}, variance {interval: ms^2}, unfused
%       {interval: ms}; method fields are matlab.lang.makeValidName of the names)
%
%   Errors: ecg_features_12lead:input (an unknown option value, fuse_features
%   without ecg, neither ecg nor delineation, a bad fs, a rhythm tolerance or
%   pattern length out of range, unknown detections), ecg_features_12lead:
%   calibration (a feature calibration that does not follow the layout),
%   OSET:missingDependency (wavedet 'required' and the wavedet package not on the
%   path), and the errors of ecg_delineate_12lead. Warning: OSET:wavedetExcluded
%   (wavedet 'exclude'). A Python integer option (pattern_max_period,
%   qrs_notch_min_peaks) given as a float such as 2.0 is refused in Python; MATLAB
%   has no integer type, so here any integer value is accepted.
%
% Requirements:
%   Signal Processing Toolbox (via ecg_delineate_12lead): when it delineates the ECG (no delineation
%     given), and with the feature fusion
%   Wavelet Toolbox (via ecg_delineate_12lead): when it delineates the ECG, with the R-peak
%     detector's default filter_type 'WAVELET'
%   wavedet (third_party) (via ecg_delineate_12lead): with the default delineation (fiducial_source
%     'bayes') and the feature fusion; not needed with wavedet 'exclude' or a delineation given;
%     MATLAB package oset_wavedet (ecg-kit port), not a MathWorks toolbox, kept in
%     third_party/wavedet with its own terms (see third_party/README.md) and added to the path by
%     setup_oset (see matlab/README.md)
%   Statistics and Machine Learning Toolbox, optional (via ecg_delineate_12lead): only for
%     delineate_params fiducial_source 'lsim'
%   Parallel Computing Toolbox, optional (via ecg_delineate_12lead): only for delineate_params
%     fiducial_source 'lsim'; runs serially without it
%
% Example:
%   % The measurement set of the PTB-XL sample record ecg_0006 (12 leads, 10 s,
%   % 500 Hz; its integer samples are 1000 per mV, that is, uV):
%   rec = load('ecg_0006.mat');
%   leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
%   f = ecg_features_12lead(double(rec.data), 500, leads);
%   fprintf('QRS %.0f ms, QT %.0f ms, STJ in V2 %.1f uV\n', f.QRS_dur_ms, f.QT_interval_ms, f.STJ_uV_V2_);
%
% References:
%   Kligfield P, Gettes LS, Bailey JJ, et al. Recommendations for the
%   standardization and interpretation of the electrocardiogram: part I.
%   Circulation 2007;115:1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200
%   Antzelevitch C, Yan GX, Ackerman MJ, et al. J-Wave syndromes expert consensus
%   conference report. Heart Rhythm 2016;13(10):e295-e324.
%   doi:10.1016/j.hrthm.2016.05.024
%   Kors JA, van Herpen G, Sittig AC, van Bemmel JH. Reconstruction of the Frank
%   vectorcardiogram from standard electrocardiographic leads: diagnostic
%   comparison of different methods. Eur Heart J 1990;11(12):1083-1092.
%   doi:10.1093/oxfordjournals.eurheartj.a059647
%   Hancock EW, Deal BJ, Mirvis DM, et al. AHA/ACCF/HRS recommendations for the
%   standardization and interpretation of the electrocardiogram: part V.
%   Circulation 2009;119:e251-e261. doi:10.1161/CIRCULATIONAHA.108.191097
%   Surawicz B, Childers R, Deal BJ, Gettes LS. AHA/ACCF/HRS recommendations for
%   the standardization and interpretation of the electrocardiogram: part III.
%   Circulation 2009;119:e235-e240. doi:10.1161/CIRCULATIONAHA.108.191095 (qR, rS
%   and rsR' patterns)
%   GE HealthCare. Marquette 12SL ECG Analysis Program, Physician Guide,
%   2056246-007 Revision 2 (12SL v24, 2025), pp. 32-33 (STJ, STM, STE; the
%   QRS-onset reference; the P baseline) and 159-160 (wave definition).
%   Strodthoff N, Mehari T, Nagel C, et al. PTB-XL+, a comprehensive
%   electrocardiographic feature dataset. Sci Data 2023;10:279.
%   doi:10.1038/s41597-023-02153-8 (the 12SL features and their descriptions)
%   Rautaharju PM, Surawicz B, Gettes LS, et al. AHA/ACCF/HRS recommendations for
%   the standardization and interpretation of the electrocardiogram: part IV.
%   Circulation 2009;119:e241-e250. doi:10.1161/CIRCULATIONAHA.108.191096 (a
%   lead's QT more than 40 ms from the others' may be in error)
%   Barold SS, Herweg B. Mobitz type II second-degree atrioventricular block: a
%   commonly overdiagnosed and misinterpreted arrhythmia. Front Cardiovasc Med
%   2024;11:1450705. doi:10.3389/fcvm.2024.1450705 (related material for
%   pr_constant_tol_ms: constant PR intervals are defined without a numeric
%   tolerance)
%   ecg-diagnosis project (2026), the neutral measurement layer
%   (ecg_diagnosis/neutral/extraction*.py).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, the neutral
%       measurement layer; OSET's fused features, detector, beat and serial
%       features, and the 12SL measurement-matrix keys)
%   2026 (v5.1.0): T_amp_uV, T_depth_uV and T_neg_depth_uV are 0 for an absent
%       T wave (the size of an absent wave; they were NaN), NaN only when the T
%       wave was not delineated; the convention of P_terminal_force_uVms for an
%       entirely negative P wave is stated in the help (value unchanged)
%   2026 (v5.1.0): ptf_monophasic ('whole_p' default, the value of 5.0.0, or
%       'zero'): the P terminal force, depth and duration in V1 of an entirely
%       negative P wave
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg
    fs
    lead_names
    opts.delineation = []
    opts.delineate_params = []
    opts.global_intervals = 'global_points'
    opts.detections = []
    opts.run_detectors = true
    opts.atrial_peaks = []
    opts.atrial_activity = []
    opts.atrial_cycle_ms = []
    opts.p_absent_in_af_flutter = true
    opts.priors = []
    opts.prior_pick = 'latest'
    opts.rr_regular_tol_ms = 120.0          % ms: features_12lead_constants().RR_CONSISTENT_MS
    opts.pp_regular_tol_ms = 160.0          % ms: features_12lead_constants().PP_CONSISTENT_MS
    opts.pr_constant_tol_ms = 40.0          % ms: features_12lead_constants().PR_CONSTANT_MS
    opts.pattern_max_period = 4             % beats: features_12lead_constants().PATTERN_MAX_PERIOD
    opts.qrs_notch_min_dip_uv = []
    opts.qrs_notch_min_peaks = 2            % count: features_12lead_constants().NOTCH_MIN_PEAKS
    opts.jpoint_dynamic_change_uv = []
    opts.pta_transient_change_uv = []
    opts.p_configuration_amp_change_uv = []
    opts.p_configuration_dur_change_ms = []
    opts.fuse_features = false
    opts.reference = '12sl'
    opts.feature_calibration = []
    opts.gate_ms = 40.0
    opts.fused_method = 'ours'
    opts.wavedet = 'required'
    opts.return_info = false %#ok<INUSA>
    opts.ptf_monophasic = 'whole_p'
end
K = constants();
id = 'ecg_features_12lead:input';
gi = text_of(opts.global_intervals);
if ~any(strcmp(gi, K.GLOBAL_INTERVALS))
    error(id, 'global_intervals: ''%s'' is not one of (''global_points'', ''lead_extremes'')', gi);
end
reference = text_of(opts.reference);
if ~any(strcmp(reference, K.REFERENCES)) && isempty(opts.feature_calibration)
    error(id, 'reference: ''%s'' is not one of (''12sl'', ''cardiologists'')', reference);
end
if ~(isnumeric(fs) && isscalar(fs) && isreal(fs) && isfinite(fs) && fs > 0)
    error(id, 'fs: not a finite positive number');
end
ptf_monophasic = text_of(opts.ptf_monophasic);
if ~any(strcmp(ptf_monophasic, {'whole_p', 'zero'}))
    error(id, 'ptf_monophasic: ''%s'' is not ''whole_p'' or ''zero''', ptf_monophasic);
end
wavedet = text_of(opts.wavedet);
if ~any(strcmp(wavedet, {'required', 'exclude'}))
    error(id, 'wavedet: ''%s'' is not ''required'' or ''exclude''', wavedet);
end
if opts.fuse_features && isempty(ecg)
    error(id, 'fuse_features needs the ECG (every method of the calibration is run on it)');
end
if isempty(opts.delineation) && isempty(ecg)
    error(id, 'ecg or delineation is needed');
end
limits = rhythm_limits(opts.rr_regular_tol_ms, opts.pp_regular_tol_ms, opts.pr_constant_tol_ms, ...
    opts.pattern_max_period, opts.qrs_notch_min_peaks);
fs = double(fs);
% Delineation of the record (the default: the point fusion calibrated to reference).
delineation = opts.delineation;
if isempty(delineation)
    kw = struct('bayes_reference', reference, 'wavedet', wavedet);
    if ~isempty(opts.delineate_params)
        names = fieldnames(opts.delineate_params);
        for i = 1 : numel(names)
            kw.(names{i}) = opts.delineate_params.(names{i});
        end
    end
    kw = nv_pairs(kw);
    delineation = ecg_delineate_12lead(ecg, fs, lead_names, kw{:});
end
leads = cellfun(@char, cellstr_of(field_or(delineation, 'leads', {})), 'UniformOutput', false);
avg = double(field_or(delineation, 'avg_beat', zeros(0, 0)));
named = field_or(delineation, 'named_points', struct());
if ~isstruct(named), named = struct(); end
lead_named = cell_of(field_or(named, 'leads', {}));
lead_pts = cellfun(@points_of, lead_named, 'UniformOutput', false);
% Per-lead points that do not match the leads are unusable: every lead is then read as not delineated.
if numel(lead_pts) ~= numel(leads)
    lead_pts = repmat({points_of(struct())}, 1, numel(leads));
end
g = points_of(field_or(named, 'global_points', struct()));
std_leads = K.STANDARD_LEADS(ismember(K.STANDARD_LEADS, leads));
f = struct();

% The detectors on the delineation (pacing, quality, atrial activity, beat classes, rhythm, morphology).
det = features_12lead_run_detectors(ecg, fs, lead_names, delineation, opts.detections, opts.run_detectors);
atrial_peaks = opts.atrial_peaks;
atrial_given = ~isempty(atrial_peaks);         % [] is Python's None: not given
atrial_activity = opts.atrial_activity;
atrial_cycle_ms = opts.atrial_cycle_ms;
if isfield(det, 'atrial') && ~isempty(det.atrial)
    a = det.atrial;
    if ~atrial_given
        atrial_peaks = field_or(a, 'p_waves', []);
        atrial_given = true;
    end
    if isempty(atrial_activity), atrial_activity = field_or(a, 'atrial_activity', []); end
    if isempty(atrial_cycle_ms), atrial_cycle_ms = field_or(a, 'atrial_cycle_ms', []); end
end
fibrillatory = is_fibrillatory(atrial_activity, K);
% No P wave in fibrillation or flutter: the P points of the average beats are absent.
if opts.p_absent_in_af_flutter && fibrillatory
    for k = {'Pon', 'P', 'Poff'}
        g.(k{1}) = [];
        for i = 1 : numel(lead_pts)
            lead_pts{i}.(k{1}) = [];
        end
    end
end
by_lead = @(ld) lead_pts{find(strcmp(leads, ld), 1, 'last')};

% Rhythm: the R peaks and the atrial events (by default those of the atrial detector, else the beats' P onsets).
r_peaks = reshape(double(field_or(delineation, 'r_peaks', zeros(1, 0))), 1, []);
beats_named = cell_of(field_or(named, 'beats', {}));
if ~atrial_given
    atrial_peaks = zeros(1, 0);
    for i = 1 : numel(beats_named)
        b = points_of(beats_named{i});
        if has(b.Pon), atrial_peaks(end + 1) = b.Pon; end %#ok<AGROW>
    end
    atrial_given = true;
end
atrial_peaks = reshape(double(atrial_peaks), 1, []);
[f, rr] = rhythm(f, r_peaks, atrial_peaks, fs, atrial_activity, atrial_cycle_ms, K);
if isempty(atrial_activity)
    f.atrial_activity = [];
else
    f.atrial_activity = text_of(atrial_activity);
end
if fibrillatory && ~isempty(atrial_cycle_ms)
    f.atrial_cycle_ms = double(atrial_cycle_ms);
else
    f.atrial_cycle_ms = NaN;
end

% Global intervals: the delineation's global points, or the extremes over the standard leads.
if strcmp(gi, 'global_points')
    pon = g.Pon; poff = g.Poff; qon = g.QRSon; qoff = g.QRSoff; toff = g.Toff;
else
    col = @(k) cellfun(@(ld) get_pt(by_lead(ld), k), std_leads, 'UniformOutput', false);
    pon = extreme(col('Pon'), false, false); poff = extreme(col('Poff'), true, false);
    qon = extreme(col('QRSon'), false, false); qoff = extreme(col('QRSoff'), true, false);
    toff = extreme(col('Toff'), true, true);
end
q_on_first = qon;
if isempty(std_leads)
    [pon, poff, qon, qoff, toff, q_on_first] = deal(NaN);
end
f.PR_interval_ms = duration(fs, pon, q_on_first);
f.P_dur_ms = duration(fs, pon, poff);
f.QRS_dur_ms = duration(fs, qon, qoff);
f.QT_interval_ms = duration(fs, qon, toff);

% Per lead: QRS waves, P wave, ST segment, T and U waves.
splits = cell(numel(leads), 3);
rr_mean = f.RR_mean_ms;
tp_start = tp_start_of(g, std_leads, by_lead, rr_mean, fs);
for i = 1 : numel(leads)
    ld = leads{i};
    x = avg(i, :);
    p = lead_pts{i};
    [f, qrs] = qrs_features(f, ld, x, fs, p, K);
    [f, pw] = p_features(f, ld, x, fs, p, K);
    f = repolarization(f, ld, x, fs, p, tp_start, K);
    [f, tw] = lead_measurements(f, ld, x, fs, p, rr_mean, qrs, K);
    splits(i, :) = {qrs, pw, tw};
end

% Frontal axes from the net QRS, P and T deflections of I and aVF.
f.QRS_axis_deg = axis_of(splits, leads, 1);
f.P_axis_deg = axis_of(splits, leads, 2);
f.T_axis_deg = axis_of(splits, leads, 3);
% The terminal negative P component in V1: depth x duration, depth, duration; 0 when the P wave ends positive.
k = find(strcmp(leads, 'V1'), 1, 'last');
if isempty(k), v1 = []; else, v1 = splits{k, 2}; end
f = p_terminal(f, v1, ptf_monophasic);
% VCG of the QRS loop between the global QRS onset and end.
f = vcg(f, avg, leads, fs, qon, qoff, K);
% The detectors' features; the beats, their classes and the atrial events; earlier ECGs.
f = features_12lead_passthrough(f, det, leads);
f.QRS_dur_noJ_ms = features_12lead_qrs_dur_no_j(f, leads, lead_pts, fs);
rec = beat_record(delineation, det, r_peaks, atrial_peaks, atrial_given, atrial_activity, g, ecg);
f = features_12lead_beat_features(f, rec, splits, avg, leads, lead_pts, fs, opts.qrs_notch_min_dip_uv, limits);
f = features_12lead_serial_features(f, opts.priors, text_of(opts.prior_pick), ...
    struct('jpoint', {opts.jpoint_dynamic_change_uv}, 'pta', {opts.pta_transient_change_uv}, ...
    'p_amp', {opts.p_configuration_amp_change_uv}, 'p_dur', {opts.p_configuration_dur_change_ms}));

% Fused intervals replace the four global intervals; QTc follows the QT.
info = struct('delineation', delineation, 'global_intervals', gi, 'atrial_peaks', atrial_peaks, ...
    'detections', det);
if opts.fuse_features
    cal = load_feature_calibration(opts.feature_calibration, reference, K);
    [fused, finfo] = fuse(ecg, fs, lead_names, cal, opts.gate_ms, opts.fused_method, wavedet, K);
    finfo.reference = field_or(cal, 'reference', []);
    for q = K.FUSED_INTERVALS
        finfo.unfused.(q{1}) = f.(q{1});
        f.(q{1}) = fused.(q{1});
    end
    info.fusion = finfo;
end
for m = K.QTC_METHODS
    f.(['QTc_' m{1} '_ms']) = double(qt_correction(f.QT_interval_ms, rr.rr_mean, method=m{1}));
end
end

% ------------------------------------------------------------------------------------------------- constants
function K = constants()
% The constants of the module (Python: the module constants of ecg_features_12lead).
K = features_12lead_constants();
K.MS_PER_S = 1000.0;            % ms per s
K.MS_PER_MIN = 60000.0;         % ms per minute: rate (bpm) = 60000 / interval (ms)
K.UV_PER_MV = 1000.0;           % uV per mV
K.VCG_LEADS = {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};   % the independent leads of the Kors matrix
K.CSE_MIN_AMP_UV = 20.0;        % uV: the smallest wave of the CSE (Kligfield et al. 2007, p. 5)
K.CSE_MIN_DUR_MS = 6.0;         % ms: ... and its shortest duration
K.ST80_MS = 80.0;               % ms after the J point: ST80
K.ST_J40_MS = 40.0;             % ms after the J point: the ST level 40 ms after J
K.ST_RR16 = 1.0 / 16.0;         % of the mean RR after the J point: GE 12SL's STM (12SL Physician Guide v24, p. 33)
K.ST_RR8 = 1.0 / 8.0;           % of the mean RR after the J point: GE 12SL's STE (ibid.)
K.MISSED_P_RATIO = 1.5;         % unitless: a P-P of at least this many median cycles spans a missed P wave
K.ROUND_HALF = 0.5;             % cycles: round(interval / median cycle) as floor(x + 1/2)
K.FULL_TURN_DEG = 360.0;        % deg
K.HALF_TURN_DEG = 180.0;        % deg
K.GLOBAL_INTERVALS = {'global_points', 'lead_extremes'};
K.REFERENCES = {'12sl', 'cardiologists'};
% the fused intervals: name -> start and end point of the delineation's global points
K.FUSED_INTERVALS = {'PR_interval_ms', 'P_dur_ms', 'QRS_dur_ms', 'QT_interval_ms'};
K.FUSED_POINTS = {{'Pon', 'QRSon'}, {'Pon', 'Poff'}, {'QRSon', 'QRSoff'}, {'QRSon', 'Toff'}};
% the shipped calibrations of the fused features (python/src/oset/data), by reference
K.CALIBRATIONS = struct('x12sl', 'ecg_features_12lead_fusion_12sl.json', ...
    'cardiologists', 'ecg_features_12lead_fusion_cardiologists.json');
K.CALIBRATION_SCHEMA = 1;
% the delineator's point names -> OSET's fiducial names
K.POINT_KEYS = {'p_onset', 'p_peak', 'p_offset', 'qrs_onset', 'qrs_offset', 't_onset', 't_peak', 't_offset', ...
    'u_onset', 'u_peak', 'u_offset'};
K.POINT_NAMES = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'Ton', 'T', 'Toff', 'Uon', 'U', 'Uoff'};
% the parameters of a fusion method (as stored in a calibration) -> the options of ecg_delineate_12lead
K.METHOD_KEYS = {'fiducial_source', 'delineator', 'wavedet_params', 'avg_kind'};
K.METHOD_OPTIONS = {'fiducial_source', 'delineator_params', 'wavedet_params', 'avg_kind'};
K.QTC_METHODS = {'bazett', 'fridericia', 'framingham', 'hodges'};   % qt_correction's methods (Python METHODS)
K.PRIME = char(8242);           % the prime of the wave names (ecg_qrs_wave_labels)
end

% ------------------------------------------------------------------------------------------------- values
% A point value is [] (absent: looked for, not there; Python None), NaN (not delineated) or a number.
function tf = absent(v)
tf = isempty(v);
end

function tf = nm(v)
tf = ~isempty(v) && isnan(v);
end

function tf = has(v)
tf = ~isempty(v) && ~isnan(v);
end

function p = points_of(named)
% Struct {fiducial: number, [] (absent) or NaN (not delineated)} of one named point struct of the delineator.
K = constants();
p = struct();
for i = 1 : numel(K.POINT_KEYS)
    k = K.POINT_KEYS{i};
    if ~isstruct(named) || ~isfield(named, k)
        p.(K.POINT_NAMES{i}) = NaN;
    elseif isempty(named.(k))
        p.(K.POINT_NAMES{i}) = [];
    else
        p.(K.POINT_NAMES{i}) = double(named.(k));
    end
end
end

function v = get_pt(p, k)
v = p.(k);
end

function d = duration(fs, a, b)
% b - a in ms; NaN when either point is absent or not delineated.
if has(a) && has(b)
    d = (b - a) * 1000.0 / fs;
else
    d = NaN;
end
end

function e = extreme(values, latest, skip_nm)
% The earliest (or latest) of the leads' points, absent leads left out: NaN when a lead's point was not delineated
% (unless skip_nm, which leaves such leads out too), when nothing is left, or every lead is absent.
used = [];
for i = 1 : numel(values)
    v = values{i};
    if nm(v)
        if skip_nm, continue; end
        e = NaN;
        return
    end
    if ~isempty(v), used(end + 1) = v; end %#ok<AGROW>
end
if isempty(used)
    e = NaN;
elseif latest
    e = max(used);
else
    e = min(used);
end
end

function a = normalize_deg(angle)
% angle in (-180, 180] (deg); Python's float modulo (the sign of the divisor).
K = constants();
a = rem(angle + K.HALF_TURN_DEG, K.FULL_TURN_DEG);
if a < 0
    a = a + K.FULL_TURN_DEG;
end
if a == 0
    a = K.FULL_TURN_DEG;
end
a = a - K.HALF_TURN_DEG;
end

function st = state_of(on, off)
% The state of a wave from its bounds: 'nm' (a bound not delineated), 'absent' (a bound absent) or 'ok'.
if nm(on) || nm(off)
    st = 'nm';
elseif absent(on) || absent(off)
    st = 'absent';
else
    st = 'ok';
end
end

% ------------------------------------------------------------------------------------------------- waves
function s = split_of(x, fs, on, off, kind, K)
% {state, waves} of the QRS (kind 'qrs') or P wave ('wave') of one lead against its level at the onset; state 'nm'
% when the split cannot be measured (a bound not delineated, or outside the beat).
st = state_of(on, off);
if strcmp(st, 'nm')
    s = {'nm', []};
    return
end
if strcmp(st, 'absent')
    s = {'absent', ecg_qrs_wave_labels(x, fs, NaN, NaN, kind=kind, name='P', absent=true)};
    return
end
ref = ecg_reference_level(x, fs, on, kind='point');
if strcmp(kind, 'qrs')
    w = ecg_qrs_wave_labels(x, fs, on, off, kind='qrs', ref=ref, min_amp=K.CSE_MIN_AMP_UV, ...
        min_dur_ms=K.CSE_MIN_DUR_MS, qs_as='QS', terminal_return=K.CSE_MIN_AMP_UV);
else
    w = ecg_qrs_wave_labels(x, fs, on, off, kind='wave', name='P', ref=ref, min_amp=K.CSE_MIN_AMP_UV, ...
        min_dur_ms=K.CSE_MIN_DUR_MS);
end
if isnan(w.polarity_code)
    s = {'nm', []};
else
    s = {'ok', w};
end
end

function v = wave_field(w, name, what)
% Field what ('amp', 'dur', 'peak') of the named wave; 0 for a size of a wave that is not there, [] for its position.
i = find(strcmp(w.names, name), 1);
if ~isempty(i)
    v = double(w.(what)(i));
elseif strcmp(what, 'peak')
    v = [];
else
    v = 0.0;
end
end

function best = pick(w, which, sgn)
% Index of the first, last or largest (|amp|, the first of equals) wave, among those of sign sgn ([]: any); [] if
% none.
n = numel(w.names);
if isempty(sgn)
    idx = 1 : n;
else
    idx = find(w.sign(1 : n) == sgn);
end
if isempty(idx)
    best = [];
    return
end
switch which
    case 'first'
        best = idx(1);
    case 'last'
        best = idx(end);
    otherwise
        best = idx(1);
        for i = idx(2 : end)
            if abs(w.amp(i)) > abs(w.amp(best))
                best = i;
            end
        end
end
end

function a = amp_of(w, which, sgn)
% Signed amplitude of the first, last or largest wave (of sign sgn); 0 when there is none.
i = pick(w, which, sgn);
if isempty(i), a = 0.0; else, a = double(w.amp(i)); end
end

function v = net_of(s)
% Largest positive plus largest negative wave amplitude (0 for a sign without a wave); NaN when not measured.
switch s{1}
    case 'nm'
        v = NaN;
    case 'absent'
        v = 0.0;
    otherwise
        v = amp_of(s{2}, 'largest', 1) + amp_of(s{2}, 'largest', -1);
end
end

function f = put(f, name, lead, v)
% f.<name>_<lead>_ = v: the field of the Python key "<name>[<lead>]".
f.(matlab.lang.makeValidName(sprintf('%s[%s]', name, lead))) = v;
end

function [f, s] = qrs_features(f, lead, x, fs, p, K)
% The QRS waves of one lead (sizes, times, net and peak-to-peak deflection, patterns).
on = p.QRSon; off = p.QRSoff;
s = split_of(x, fs, on, off, 'qrs', K);
st = s{1}; w = s{2};
P = K.PRIME;
sizes = {'Q_amp_uV', 'Q', 'amp', true; 'R_amp_uV', 'R', 'amp', false; 'Rp_amp_uV', ['R' P], 'amp', false; ...
    'S_amp_uV', 'S', 'amp', true; 'Sp_amp_uV', ['S' P], 'amp', true; 'QS_amp_uV', 'QS', 'amp', true; ...
    'Q_dur_ms', 'Q', 'dur', false; 'R_dur_ms', 'R', 'dur', false; 'S_dur_ms', 'S', 'dur', false; ...
    'Rp_dur_ms', ['R' P], 'dur', false; 'QS_dur_ms', 'QS', 'dur', false};
% Sizes: magnitudes for the negative waves; 0 for a wave the complex does not have, or an absent QRS.
for i = 1 : size(sizes, 1)
    if strcmp(st, 'nm')
        v = NaN;
    elseif strcmp(st, 'absent')
        v = 0.0;
    else
        v = wave_field(w, sizes{i, 2}, sizes{i, 3});
        if sizes{i, 4}, v = abs(v); end
    end
    f = put(f, sizes{i, 1}, lead, v);
end
ok = strcmp(st, 'ok');
% R peak time: QRS onset to the peak of the last positive wave (R' when there is one); the initial r peak time: to
% the peak of the first wave when it is positive, 0 when the QRS starts negative.
last_pos = [];
if ok, last_pos = pick(w, 'last', 1); end
if ~isempty(last_pos)
    f = put(f, 'R_peak_time_ms', lead, duration(fs, on, double(w.peak(last_pos))));
else
    f = put(f, 'R_peak_time_ms', lead, NaN);
end
first = [];
if ok, first = pick(w, 'first', []); end
if ~ok
    f = put(f, 'R_initial_peak_time_ms', lead, NaN);
elseif isempty(first) || w.sign(first) < 0
    f = put(f, 'R_initial_peak_time_ms', lead, 0.0);
else
    f = put(f, 'R_initial_peak_time_ms', lead, duration(fs, on, double(w.peak(first))));
end
r_peak = [];
if ok, r_peak = wave_field(w, 'R', 'peak'); end
if ~isempty(r_peak)
    f = put(f, 'R1_peak_time_ms', lead, duration(fs, on, r_peak));
else
    f = put(f, 'R1_peak_time_ms', lead, NaN);
end
% Net and peak-to-peak deflection.
f = put(f, 'QRS_net_uV', lead, net_of(s));
if strcmp(st, 'nm')
    pp = NaN;
elseif strcmp(st, 'absent')
    pp = 0.0;
else
    pp = amp_of(w, 'largest', 1) - amp_of(w, 'largest', -1);
end
f = put(f, 'QRS_pp_uV', lead, pp);
% Patterns of the named waves (Hancock et al. 2009, p. 3 and Surawicz et al. 2009 for qR, rS, rsR').
if ok, names = w.names; else, names = {}; end
amp = @(n) abs(w.amp(find(strcmp(names, n), 1)));
flags = {'QS_complex', isequal(names, {'QS'}); ...
    'qR_pattern', isequal(names, {'Q', 'R'}) && amp('Q') < amp('R'); ...
    'rS_pattern', isequal(names, {'R', 'S'}) && amp('R') < amp('S'); ...
    'rsR_pattern', numel(names) >= 3 && isequal(names(1 : 3), {'R', 'S', ['R' P]})};
for i = 1 : size(flags, 1)
    if ok, v = double(flags{i, 2}); else, v = NaN; end
    f = put(f, flags{i, 1}, lead, v);
end
end

function [f, s] = p_features(f, lead, x, fs, p, K)
% The P wave of one lead (largest upright component, initial positive component, duration).
s = split_of(x, fs, p.Pon, p.Poff, 'wave', K);
switch s{1}
    case 'nm'
        amp = NaN; ini = NaN;
    case 'absent'
        amp = 0.0; ini = 0.0;
    otherwise
        w = s{2};
        amp = amp_of(w, 'largest', 1);
        first = pick(w, 'first', []);
        if ~isempty(first) && w.sign(first) < 0
            ini = 0.0;
        else
            ini = amp_of(w, 'first', 1);
        end
end
f = put(f, 'P_amp_uV', lead, amp);
f = put(f, 'P_initial_pos_uV', lead, ini);
f = put(f, 'P_lead_dur_ms', lead, duration(fs, p.Pon, p.Poff));
end

function m = mean_level(x, fs, a, b)
% Mean of the lead over [a, b] (exact for the piecewise-linear signal); NaN when a bound is missing.
if ~(has(a) && has(b))
    m = NaN;
else
    m = ecg_reference_level(x, fs, a, b, kind='mean');
end
end

function v = value_at(x, fs, at, ref, offset_ms)
% The signal at at + offset_ms minus ref (NaN when a point or the level is missing).
if nargin < 5, offset_ms = 0.0; end
if ~has(at) || ~isfinite(ref)
    v = NaN;
else
    v = ecg_wave_amplitude(x, fs, at, kind='value', ref=ref, offset_ms=offset_ms);
end
end

function d = depth(v)
% The depth of the negative part of a signed amplitude, max(0, -v) (NaN kept).
if isnan(v), d = v; else, d = max(0.0, -v); end
end

function r = qrs_level(x, fs, p)
% The level of the lead at its QRS onset (NaN without a QRS onset).
if has(p.QRSon)
    r = ecg_reference_level(x, fs, p.QRSon, kind='point');
else
    r = NaN;
end
end

function f = repolarization(f, lead, x, fs, p, tp_start, K)
% The ST segment, T and U waves of one lead.
ref = qrs_level(x, fs, p);
j = p.QRSoff;
stj = value_at(x, fs, j, ref);
f = put(f, 'STJ_uV', lead, stj);
f = put(f, 'STJ_depression_uV', lead, depth(stj));
f = put(f, 'ST80_uV', lead, value_at(x, fs, j, ref, K.ST80_MS));
f = put(f, 'ST_J40_uV', lead, value_at(x, fs, j, ref, K.ST_J40_MS));
% The PR (PQ) segment and the TP segment (end of the previous beat's repolarization to P onset); no TP segment
% when that end lies at or after P onset (a fast rate at which T runs into P).
pq = mean_level(x, fs, p.Poff, p.QRSon);
tp = NaN;
if isfinite(tp_start) && has(p.Pon) && tp_start < p.Pon
    tp = mean_level(x, fs, tp_start, p.Pon);
end
if isfinite(pq) && isfinite(tp)
    f = put(f, 'STJ_iso_uV', lead, value_at(x, fs, j, (pq + tp) / 2.0));
else
    f = put(f, 'STJ_iso_uV', lead, NaN);
end
if isfinite(pq)
    f = put(f, 'STJ_PR_depression_uV', lead, depth(value_at(x, fs, j, pq)));
else
    f = put(f, 'STJ_PR_depression_uV', lead, NaN);
end
if isfinite(pq) && isfinite(tp)
    f = put(f, 'PTa_shift_uV', lead, pq - tp);
else
    f = put(f, 'PTa_shift_uV', lead, NaN);
end
% T amplitude at the T peak; without one, the extreme farthest from the level between T onset (or the J point) and
% T end. An absent T wave (the delineation marks neither a T peak nor a T end) has size 0: the missing-value rule
% of the help, as for the P and U waves; NaN only for a T wave that was not delineated.
t_absent = absent(p.T) && absent(p.Toff);
if t_absent
    t_amp = 0.0;
elseif has(p.T)
    t_amp = value_at(x, fs, p.T, ref);
else
    if has(p.Ton), start = p.Ton; else, start = j; end
    if has(start) && has(p.Toff) && isfinite(ref)
        t_amp = ecg_wave_amplitude(x, fs, start, p.Toff, kind='extreme', ref=ref, extreme='abs');
    else
        t_amp = NaN;
    end
end
f = put(f, 'T_amp_uV', lead, t_amp);
f = put(f, 'T_depth_uV', lead, depth(t_amp));
if has(j) && has(p.Toff) && isfinite(ref)
    low = ecg_wave_amplitude(x, fs, j, p.Toff, kind='extreme', ref=ref, extreme='min');
else
    low = NaN;
end
if t_absent, low = 0.0; end
f = put(f, 'T_neg_depth_uV', lead, depth(low));
% U amplitude at the U peak; 0 when the delineation marks no U wave.
if absent(p.U)
    f = put(f, 'U_amp_uV', lead, 0.0);
else
    f = put(f, 'U_amp_uV', lead, value_at(x, fs, p.U, ref));
end
end

function s = components(x, fs, on, off, name, ref, K)
% {state, waves} of the P or T wave (name) of one lead split at the crossings of ref (a level or the line of
% ecg_reference_level), the CSE smallest wave counting; state 'nm' when it cannot be measured.
st = state_of(on, off);
if strcmp(st, 'nm')
    s = {'nm', []};
    return
end
if strcmp(st, 'absent')
    s = {'absent', ecg_qrs_wave_labels(x, fs, NaN, NaN, kind='wave', name=name, absent=true)};
    return
end
w = ecg_qrs_wave_labels(x, fs, on, off, kind='wave', name=name, ref=ref, min_amp=K.CSE_MIN_AMP_UV, ...
    min_dur_ms=K.CSE_MIN_DUR_MS);
if isnan(w.polarity_code)
    s = {'nm', []};
else
    s = {'ok', w};
end
end

function v = component(s, i, what)
% Field what ('amp', 'dur', 'area') of the i-th wave of a split (1: P, T or the first QRS wave; 2: P', T'); 0 for a
% wave that is not there (the size of an absent wave), NaN when the split was not measured.
if strcmp(s{1}, 'nm')
    v = NaN;
elseif strcmp(s{1}, 'absent') || i > numel(s{2}.names)
    v = 0.0;
else
    v = double(s{2}.(what)(i));
end
end

function [f, ts] = lead_measurements(f, lead, x, fs, p, rr_mean, qrs, K)
% The measurements of the GE 12SL measurement matrix that the other per-lead features lack (see the help): ST at
% J + RR/16 and J + RR/8, the lead's QRS duration and area, S' duration, P onset level, the P and P' and the T and
% T' waves. Returns the T split (for the T axis).
ref = qrs_level(x, fs, p);
j = p.QRSoff;
% ST levels at fractions of the mean RR interval after the J point, against the level at QRS onset.
keys = {'ST_RR16_uV', 'ST_RR8_uV'};
fracs = [K.ST_RR16, K.ST_RR8];
for i = 1 : 2
    if has(j) && isfinite(ref) && isfinite(rr_mean)
        v = ecg_wave_amplitude(x, fs, j, kind='value', ref=ref, rr_fraction=fracs(i), rr_ms=rr_mean);
    else
        v = NaN;
    end
    f = put(f, keys{i}, lead, v);
end
% The lead's QRS: duration (onset to end), net area against the QRS-onset level, S' duration.
st = qrs{1};
f = put(f, 'QRS_lead_dur_ms', lead, duration(fs, p.QRSon, j));
switch st
    case 'nm'
        f = put(f, 'QRS_area_uVms', lead, NaN);
        f = put(f, 'Sp_dur_ms', lead, NaN);
    case 'absent'
        f = put(f, 'QRS_area_uVms', lead, 0.0);
        f = put(f, 'Sp_dur_ms', lead, 0.0);
    otherwise
        f = put(f, 'QRS_area_uVms', lead, ecg_wave_area(x, fs, p.QRSon, j, mode='signed', ref=ref));
        f = put(f, 'Sp_dur_ms', lead, wave_field(qrs{2}, ['S' K.PRIME], 'dur'));
end
% The level at P onset against the QRS-onset level; NaN without a P onset.
f = put(f, 'P_onset_amp_uV', lead, value_at(x, fs, p.Pon, ref));
% P and P' against the line from P onset to P end (12SL's P baseline), signed; their durations and areas.
if has(p.Pon) && has(p.Poff)
    line = ecg_reference_level(x, fs, p.Pon, p.Poff, kind='line');
else
    line = NaN;
end
ps = components(x, fs, p.Pon, p.Poff, 'P', line, K);
f = put(f, 'P_signed_amp_uV', lead, component(ps, 1, 'amp'));
f = put(f, 'P_area_uVms', lead, component(ps, 1, 'area'));
f = put(f, 'Pp_amp_uV', lead, component(ps, 2, 'amp'));
f = put(f, 'Pp_dur_ms', lead, component(ps, 2, 'dur'));
f = put(f, 'Pp_area_uVms', lead, component(ps, 2, 'area'));
% T and T' against the QRS-onset level, from T onset (else the J point) to T end, signed.
if has(p.Ton), start = p.Ton; else, start = j; end
ts = components(x, fs, start, p.Toff, 'T', ref, K);
f = put(f, 'T_area_uVms', lead, component(ts, 1, 'area'));
f = put(f, 'Tp_amp_uV', lead, component(ts, 2, 'amp'));
f = put(f, 'Tp_dur_ms', lead, component(ts, 2, 'dur'));
end

% ------------------------------------------------------------------------------------------------- rhythm
function [f, rr] = rhythm(f, r_peaks, atrial_peaks, fs, activity, cycle_ms, K)
% Rates, intervals and regularity from the R peaks and the atrial events.
if isempty(r_peaks)
    rp = NaN;                    % Python None: not available
else
    rp = r_peaks;
end
rr = rhythm_regularity(rp, atrial_peaks, fs);
f.ventricular_rate_bpm = rr.ventricular_rate;
f.atrial_rate_bpm = atrial_rate(rr, activity, cycle_ms, K);
map = {'RR_mean_ms', 'rr_mean'; 'RR_sd_ms', 'rr_sd'; 'RR_cv_ratio', 'rr_cv'; 'RR_range_ms', 'rr_range'; ...
    'RR_variation_pct', 'rr_range_pct'; 'PP_mean_ms', 'pp_mean'; 'PP_sd_ms', 'pp_sd'; 'PP_cv_ratio', 'pp_cv'; ...
    'PP_range_ms', 'pp_range'; 'PP_variation_pct', 'pp_range_pct'; 'atrial_per_RR_mean_count', ...
    'atrial_per_rr_mean'; 'atrial_per_RR_mode_count', 'atrial_per_rr_mode'; 'atrial_events_count', ...
    'atrial_count'; 'R_peaks_count', 'ventricular_count'};
for i = 1 : size(map, 1)
    f.(map{i, 1}) = double(rr.(map{i, 2}));
end
if isempty(rr.rr), f.RR_max_ms = NaN; else, f.RR_max_ms = double(max(rr.rr)); end
per = rr.atrial_per_rr;
if isempty(per)
    f.atrial_per_RR_min_count = NaN;
    f.atrial_per_RR_max_count = NaN;
else
    f.atrial_per_RR_min_count = double(min(per));
    f.atrial_per_RR_max_count = double(max(per));
end
end

function a = atrial_rate(rr, activity, cycle_ms, K)
% The atrial rate (bpm): of the flutter or fibrillatory cycle when given, else of the atrial events, with the P
% waves the delineation missed counted (see the help).
if is_fibrillatory(activity, K)
    if ~isempty(cycle_ms) && isfinite(cycle_ms) && cycle_ms > 0
        a = K.MS_PER_MIN / double(cycle_ms);
    else
        a = double(rr.atrial_rate);
    end
    return
end
pp = double(rr.pp);
if ~isfinite(rr.atrial_rate) || numel(pp) < 2
    a = double(rr.atrial_rate);
    return
end
% The lower median P-P is the reference cycle: with as many spanning intervals as single ones the single cycle is
% kept.
s = sort(pp);
ref = s(floor((numel(pp) - 1) / 2) + 1);
if ref <= 0
    a = double(rr.atrial_rate);
    return
end
% An interval of at least MISSED_P_RATIO reference cycles spans round(interval / ref) cycles (missed P waves).
cycles = 0;
for v = pp
    if v >= K.MISSED_P_RATIO * ref
        cycles = cycles + max(1, fix(v / ref + K.ROUND_HALF));
    else
        cycles = cycles + 1;
    end
end
if cycles == numel(pp)
    a = double(rr.atrial_rate);
    return
end
total = 0;
for v = pp
    total = total + v;           % left to right, as Python's sum
end
a = K.MS_PER_MIN / (total / cycles);
end

function tf = is_fibrillatory(activity, K)
tf = ~isempty(activity) && (ischar(activity) || isstring(activity)) && any(strcmp(char(activity), K.FIBRILLATORY));
end

% ------------------------------------------------------------------------------------------------- VCG
function f = vcg(f, avg, leads, fs, on, off, K)
% The QRS loop of the Kors VCG from on to off (samples of the average beat).
keys = {'VCG_QRS_max_mag_uV', 'VCG_QRS_max_time_ms', 'VCG_QRS_max_frontal_deg', 'VCG_QRS_max_horizontal_deg', ...
    'VCG_QRS_mean_frontal_deg', 'VCG_QRS_mean_horizontal_deg', 'VCG_QRS_horizontal_rotation_pct', ...
    'VCG_QRS_spatial_velocity_mean_ratio'};
for i = 1 : numel(keys)
    f.(keys{i}) = NaN;
end
n = size(avg, 2);
if ~(has(on) && has(off)) || off <= on || ~all(ismember(K.VCG_LEADS, leads))
    return
end
if ~(1 <= on && on <= n && 1 <= off && off <= n)
    return
end
% Every lead against its value at the QRS onset, in mV, so that the loop starts at the origin.
rows = zeros(numel(K.VCG_LEADS), n);
% A non-finite sample in an independent lead makes the whole loop undefined (features left NaN).
for i = 1 : numel(K.VCG_LEADS)
    x = avg(find(strcmp(leads, K.VCG_LEADS{i}), 1), :);
    if ~all(isfinite(x))
        return
    end
    rows(i, :) = (1.0 / K.UV_PER_MV) * (x - ecg_reference_level(x, fs, on, kind='point'));
end
xyz = vcg_construction(rows, K.VCG_LEADS, [], [], method='kors');
% The maximum spatial vector, its time from the onset and its angles.
[k, v] = vcg_max_vector(xyz, on, off);
if isfinite(k)
    f.VCG_QRS_max_mag_uV = double(vcg_magnitude(v(:))) * K.UV_PER_MV;
    f.VCG_QRS_max_time_ms = (k - on) * K.MS_PER_S / fs;
    f.VCG_QRS_max_frontal_deg = angle_of(v, 'frontal');
    f.VCG_QRS_max_horizontal_deg = angle_of(v, 'horizontal');
end
% The mean vector (the areas over the QRS), the rotation of the horizontal loop and the mean spatial velocity.
m = vcg_mean_vector(xyz, on, off);
f.VCG_QRS_mean_frontal_deg = angle_of(m, 'frontal');
f.VCG_QRS_mean_horizontal_deg = angle_of(m, 'horizontal');
f.VCG_QRS_horizontal_rotation_pct = double(vcg_rotation_index(xyz, on, off, plane='horizontal'));
f.VCG_QRS_spatial_velocity_mean_ratio = double(vcg_mean_spatial_velocity(xyz, fs, on, on + 1.0 * (off - on), ...
    norm='sum_abs'));
end

function a = angle_of(v, plane)
% Angle (deg, in (-180, 180]) of the projection of the vector v on plane; NaN when undefined.
deg = vcg_plane_angle(double(v(:)), plane=plane);
if isfinite(deg), a = normalize_deg(double(deg)); else, a = NaN; end
end

% ------------------------------------------------------------------------------------------------- fusion
function out = load_feature_calibration(calibration, reference, K)
% The feature calibration (struct, JSON path, or [] for the shipped one of reference), checked.
persistent cache
if isempty(cache), cache = containers.Map(); end
id = 'ecg_features_12lead:calibration';
if isempty(calibration)
    ref = matlab.lang.makeValidName(reference);
    if ~isfield(K.CALIBRATIONS, ref)
        error('ecg_features_12lead:input', 'reference: ''%s'' is not one of (''12sl'', ''cardiologists'')', ...
            reference);
    end
    key = K.CALIBRATIONS.(ref);
    if ~isKey(cache, key)
        % python/src/oset/data of the repository, from matlab/tools/ecg/features
        here = fileparts(mfilename('fullpath'));
        file = fullfile(here, '..', '..', '..', '..', 'python', 'src', 'oset', 'data', key);
        if ~isfile(file)
            error(id, ['feature calibration: the package holds none for reference ''%s'' (oset/data/%s); ' ...
                'pass feature_calibration'], reference, key);
        end
        cache(key) = jsondecode(fileread(file, 'Encoding', 'UTF-8'));
    end
    cal = cache(key);
elseif isstruct(calibration)
    cal = calibration;
else
    cal = jsondecode(fileread(char(calibration), 'Encoding', 'UTF-8'));
end
if ~isfield(cal, 'schema_version') || ~isequal(double(cal.schema_version), K.CALIBRATION_SCHEMA)
    error(id, 'feature calibration: schema_version expected %d', K.CALIBRATION_SCHEMA);
end
quantities = field_or(cal, 'quantities', struct());
missing = K.FUSED_INTERVALS(~cellfun(@(q) isstruct(quantities) && isfield(quantities, q), K.FUSED_INTERVALS));
if ~isempty(missing) || ~isfield(cal, 'methods')
    error(id, ['feature calibration: ''methods'' and the quantities {%s} are needed ' ...
        '(missing: {%s})'], strjoin(K.FUSED_INTERVALS, ', '), strjoin(missing, ', '));
end
out = cal;
out.quantities = struct();
for i = 1 : numel(K.FUSED_INTERVALS)
    q = K.FUSED_INTERVALS{i};
    c = fusion_blue_load(cal.quantities.(q));
    names = cellstr_of(c.method_names);
    bad = names(~cellfun(@(m) isfield(cal.methods, matlab.lang.makeValidName(m)), names));
    if ~isempty(bad)
        error(id, 'feature calibration: %s names methods without parameters: {%s}', q, strjoin(bad, ', '));
    end
    out.quantities.(q) = c;
end
methods = fieldnames(cal.methods);
for i = 1 : numel(methods)
    method_kwargs(cal.methods.(methods{i}), K);  % a parameter ecg_delineate_12lead does not take is an error
end
end

function iv = method_intervals(out, fs, K)
% {interval name: ms} of the global points of one delineation (NaN when a point is missing).
g = out.global_points;
iv = struct();
for i = 1 : numel(K.FUSED_INTERVALS)
    pts = K.FUSED_POINTS{i};
    a = double(g.(pts{1})); b = double(g.(pts{2}));
    if isfinite(a) && isfinite(b)
        iv.(K.FUSED_INTERVALS{i}) = duration(fs, a, b);
    else
        iv.(K.FUSED_INTERVALS{i}) = NaN;
    end
end
end

function kw = method_kwargs(spec, K)
% The name-value options of ecg_delineate_12lead of one fusion method's stored parameters.
names = fieldnames(spec);
bad = sort(names(~ismember(names, K.METHOD_KEYS)));
if ~isempty(bad)
    error('ecg_features_12lead:calibration', 'feature calibration: method parameters {%s} are not supported', ...
        strjoin(bad, ', '));
end
kw = {};
for i = 1 : numel(names)
    kw(end + 1 : end + 2) = {K.METHOD_OPTIONS{strcmp(K.METHOD_KEYS, names{i})}, spec.(names{i})}; %#ok<AGROW>
end
end

function [fused, info] = fuse(ecg, fs, lead_names, cal, gate_ms, fused_method, wavedet, K)
% {interval: fused ms} and the fusion info, every method of the calibration run on the record; an interval that
% fused_method (a method of the calibration, or []) does not give is not fused (NaN). The methods whose
% fiducial_source is 'wavedet' need the wavedet package: with wavedet 'exclude' they are not run (NaN intervals,
% left out by fusion_blue; listed in excluded, with the warning OSET:wavedetExcluded).
names = {};
for i = 1 : numel(K.FUSED_INTERVALS)
    names = [names, reshape(cellstr_of(cal.quantities.(K.FUSED_INTERVALS{i}).method_names), 1, [])]; %#ok<AGROW>
end
names = unique(names);           % sorted, as Python's sorted(set)
spec_of = @(m) cal.methods.(matlab.lang.makeValidName(m));
wd = names(cellfun(@(m) strcmp(text_of(field_or(spec_of(m), 'fiducial_source', '')), 'wavedet'), names));
if strcmp(wavedet, 'exclude'), excluded = wd; else, excluded = {}; end
if ~isempty(excluded)
    warning('OSET:wavedetExcluded', ['wavedet="exclude": the feature fusion ran without its wavedet-based ' ...
        'methods {%s}; its results differ from those of the full fusion'], strjoin(wd, ', '));
end
nan_iv = struct();
for i = 1 : numel(K.FUSED_INTERVALS), nan_iv.(K.FUSED_INTERVALS{i}) = NaN; end
values = struct(); failed = struct();
for i = 1 : numel(names)
    m = names{i};
    fm = matlab.lang.makeValidName(m);
    if any(strcmp(excluded, m))
        values.(fm) = nan_iv;
        continue
    end
    kw = method_kwargs(spec_of(m), K);
    try
        values.(fm) = method_intervals(ecg_delineate_12lead(ecg, fs, lead_names, kw{:}), fs, K);
    catch err
        if strcmp(err.identifier, 'ecg_delineate_12lead:param')
            rethrow(err)         % a configuration error is not a missing interval
        elseif strcmp(err.identifier, 'OSET:missingDependency')
            if ~any(strcmp(wd, m)), rethrow(err); end
            error('OSET:missingDependency', ['ecg_features_12lead (fuse_features), method ''%s'': %s; or pass ' ...
                'wavedet=''exclude'' to fuse without the wavedet-based methods (an install without the ' ...
                'optional wavedet package; a warning is issued and the results differ from the full fusion)'], ...
                m, err.message);
        end
        failed.(fm) = err.message;   % a method that fails on this record gives no interval
        values.(fm) = nan_iv;
    end
end
fused = struct();
info = struct('values', values, 'failed', failed, 'excluded', {excluded}, 'weights', struct(), ...
    'variance', struct());
for i = 1 : numel(K.FUSED_INTERVALS)
    q = K.FUSED_INTERVALS{i};
    c = cal.quantities.(q);
    mn = cellstr_of(c.method_names);
    row = cellfun(@(m) values.(matlab.lang.makeValidName(m)).(q), mn);
    % The wave's presence is fused_method's: an interval that method does not give is not fused.
    if ~isempty(fused_method) && any(strcmp(mn, text_of(fused_method))) && ...
            ~isfinite(values.(matlab.lang.makeValidName(text_of(fused_method))).(q))
        fused.(q) = NaN;
        continue
    end
    [est, w, fi] = fusion_blue(row, c, gate=gate_ms);
    fused.(q) = double(est);
    for k = 1 : numel(mn)
        info.weights.(q).(matlab.lang.makeValidName(mn{k})) = double(w(k));
    end
    info.variance.(q) = double(fi.variance);
end
end

function limits = rhythm_limits(rr_ms, pp_ms, pr_ms, max_period, notch_peaks)
% The limits of features_12lead_beat_features, checked: tolerances finite and >= 0 (ms), the pattern period an
% integer >= 1 (beats), the notch peaks an integer >= 2 (count).
id = 'ecg_features_12lead:input';
limits = struct();
tol = {'rr_regular_tol_ms', 'rr_ms', rr_ms; 'pp_regular_tol_ms', 'pp_ms', pp_ms; ...
    'pr_constant_tol_ms', 'pr_ms', pr_ms};
for i = 1 : size(tol, 1)
    v = tol{i, 3};
    if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 0)
        error(id, '%s: not a finite non-negative number (ms)', tol{i, 1});
    end
    limits.(tol{i, 2}) = double(v);
end
ints = {'pattern_max_period', 'max_period', max_period, 1; 'qrs_notch_min_peaks', 'notch_peaks', notch_peaks, 2};
for i = 1 : size(ints, 1)
    v = ints{i, 3};
    if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v == fix(v) && v >= ints{i, 4})
        error(id, '%s: not an integer of at least %d', ints{i, 1}, ints{i, 4});
    end
    limits.(ints{i, 2}) = double(v);
end
end

% ------------------------------------------------------------------------------------------------- beats
function rec = beat_record(delineation, det, r_peaks, atrial_peaks, atrial_given, activity, g, ecg)
% The beats as the beat features read them: R peaks, per-beat points (delineator names, record axis; NaN for a
% point not delineated, [] for an absent one), classes, dominance, atrial events, record length, global points.
named = field_or(delineation, 'named_points', struct());
if ~isstruct(named), named = struct(); end
pts = cell_of(field_or(named, 'beats', {}));
classes = [];
has_classes = false;
if isfield(det, 'beats') && ~isempty(det.beats)
    bc = field_or(det.beats, 'beat_class', {});
    if ischar(bc) || isstring(bc), bc = cellstr(bc); end
    if iscell(bc) && ~any(cellfun(@(c) isempty(c) || ~(ischar(c) || isstring(c)), bc))
        classes = cellfun(@char, bc, 'UniformOutput', false);
        has_classes = true;
    end
end
if isfield(delineation, 'dominant')
    normal = logical(reshape(delineation.dominant, 1, []));
    has_normal = true;
else
    normal = []; has_normal = false;
end
if isfield(delineation, 'ecg_filtered')
    n_samples = size(delineation.ecg_filtered, 2);
elseif ~isempty(ecg)
    n_samples = size(ecg, 2);
else
    n_samples = 0;
end
r = reshape(double(r_peaks), 1, []);
if numel(pts) ~= numel(r)
    pts = repmat({struct()}, 1, numel(r));
end
if has_classes && numel(classes) ~= numel(r)
    classes = []; has_classes = false;
end
if has_normal && numel(normal) ~= numel(r)
    normal = []; has_normal = false;
end
rec = struct('r', r, 'points', {pts}, 'classes', {classes}, 'has_classes', has_classes, 'normal', {normal}, ...
    'has_normal', has_normal, 'p_waves', reshape(double(atrial_peaks), 1, []), 'has_p', atrial_given, ...
    'activity', {activity}, 'n_samples', n_samples, 'global', g);
end

function t = tp_start_of(g, std_leads, by_lead, rr_mean, fs)
% Start of the TP segment on the average beat's axis (samples): the end of the previous beat's repolarization, the
% latest of the global T end (else the latest T end over the standard leads) and any standard lead's U end, minus
% the mean RR interval; at least the first sample (1). NaN without a T end or a mean RR.
t_end = g.Toff;
if ~has(t_end)
    t_end = extreme(cellfun(@(ld) get_pt(by_lead(ld), 'Toff'), std_leads, 'UniformOutput', false), true, true);
end
if ~has(t_end) || ~isfinite(rr_mean)
    t = NaN;
    return
end
u_end = extreme(cellfun(@(ld) get_pt(by_lead(ld), 'Uoff'), std_leads, 'UniformOutput', false), true, true);
if has(u_end), e = max(t_end, u_end); else, e = t_end; end
t = max(1.0, e - rr_mean * fs / 1000.0);
end

function a = axis_of(splits, leads, which)
% Frontal axis (deg) of the net deflections of I and aVF (which: 1 QRS, 2 P, 3 T).
i = find(strcmp(leads, 'I'), 1, 'last');
k = find(strcmp(leads, 'aVF'), 1, 'last');
if isempty(i) || isempty(k)
    a = NaN;
    return
end
x = net_of(splits{i, which});
y = net_of(splits{k, which});
if isnan(x) || isnan(y)
    a = NaN;
else
    a = double(ecg_frontal_axis(x, y));
end
end

function f = p_terminal(f, s, monophasic)
% Terminal negative P component of one lead (V1): its depth x duration (P terminal force), depth and duration from
% the last wave of the P split; 0 when the P wave ends positive or is absent (the size of an absent wave), NaN when
% the P wave was not measured (not delineated, outside the beat, or no V1). Convention: the last wave of an entirely
% negative (monophasic) P wave is the whole wave, so its force is the P depth x the P duration (monophasic
% 'whole_p'); with 'zero' the three are 0 for such a wave (no positive part before the negative one).
keys = {'P_terminal_force_uVms', 'P_terminal_neg_amp_uV', 'P_terminal_neg_dur_ms'};
if isempty(s), s = {'nm', []}; end
if ~strcmp(s{1}, 'ok')
    for i = 1 : 3
        if strcmp(s{1}, 'absent'), f.(keys{i}) = 0.0; else, f.(keys{i}) = NaN; end
    end
    return
end
w = s{2};
last = pick(w, 'last', []);
if isempty(last) || w.sign(last) > 0 || (strcmp(monophasic, 'zero') && ~any(w.sign > 0))
    for i = 1 : 3, f.(keys{i}) = 0.0; end
    return
end
amp = abs(double(w.amp(last)));
dur = double(w.dur(last));
f.P_terminal_force_uVms = amp * dur;
f.P_terminal_neg_amp_uV = amp;
f.P_terminal_neg_dur_ms = dur;
end

% ------------------------------------------------------------------------------------------------- utilities
function v = field_or(s, name, default)
if isstruct(s) && isscalar(s) && isfield(s, name)
    v = s.(name);
else
    v = default;
end
end

function c = cell_of(x)
% A list of structs as a 1 x n cell array (a cell array, a struct array, or [] for none).
if iscell(x)
    c = reshape(x, 1, []);
elseif isstruct(x)
    c = reshape(num2cell(x), 1, []);
else
    c = {};
end
end

function c = cellstr_of(x)
if iscell(x)
    c = reshape(cellfun(@char, x, 'UniformOutput', false), 1, []);
elseif isstring(x)
    c = reshape(cellstr(x), 1, []);
elseif ischar(x)
    c = {x};
else
    c = {};
end
end

function t = text_of(x)
if isstring(x), t = char(x); elseif ischar(x), t = x; else, t = ''; end
end

function c = nv_pairs(s)
names = fieldnames(s);
c = cell(1, 2 * numel(names));
for i = 1 : numel(names)
    c{2 * i - 1} = names{i};
    c{2 * i} = s.(names{i});
end
end
