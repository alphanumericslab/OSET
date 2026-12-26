function out = rhythm_analysis_12lead(delineation, fs, opts)
% rhythm_analysis_12lead - Rhythm of a delineated 12-lead ECG: sinus origin, the rhythm label, AV conduction, RR regularity, ventricular ectopy and runs, chaotic ventricular activity, paroxysmal onset, T-wave alternans and blocked premature atrial beats.
%
%   It reads the atrial events and the type of atrial activity of
%   atrial_activity_12lead and the beat classes of beat_classify_12lead:
%
%   - sinus_origin: discrete P waves of one morphology before the dominant
%     beats, upright in sinus_p_positive_leads ('Normal P wave axis and
%     morphology', 'positive in Lead II', Emory; ectopic atrial P waves 'are
%     most easily seen when the P waves are negative in the inferior leads',
%     Drezner et al. 2017). The P polarity is the net P area of the average
%     beat when its P wave is time-locked, else of the mean QRS-T residual
%     over the detected P waves.
%   - sinus_P_wave: the P wave of the average beat is not inverted or flat in
%     aVF (flat: below flat_p_uv).
%   - rhythm and sinus_rhythm: sinus origin with 1:1 conduction (or Mobitz /
%     other conduction without dissociation); sinus arrhythmia when the PP
%     range of consecutive conducted sinus P waves exceeds
%     sinus_arrhythmia_pp_ms or sinus_arrhythmia_pp_pct of their mean
%     ('Longest and shortest P-P intervals vary by > 0.16 seconds or 10%',
%     Emory; sinus_arrhythmia_rule); ectopic atrial rhythm; junctional escape
%     rhythm (no P waves, regular narrow QRS); supraventricular tachycardia
%     (narrow QRS above tachy_bpm without sinus P waves); ventricular
%     tachycardia (wide dominant QRS above tachy_bpm without 1:1 conduction,
%     '>=3 consecutive beats with a rate >100 b.p.m. originating from the
%     ventricles', ESC 2022); atrial fibrillation and flutter from the atrial
%     activity.
%   - av_conduction, AV_dissociation, AV_conduction_ratio, dropped_QRS,
%     PR_before_drop, capture_beats, blocked_P_in_median:
%     av_conduction_pattern on the P onsets and the QRS onsets of the beats
%     that can be conducted (not ventricular, junctional, paced or fusion);
%     with discrete P waves not conducted 1:1 and a regular atrial rhythm
%     faster than the ventricles, on the marched P waves (those hidden in a
%     QRS-T included). blocked_P_in_median: 2:1 conduction with the blocked P
%     waves at a constant distance (within sync_tol_ms) from the preceding
%     QRS.
%   - PP_shortening_before_pause: a pause (a PP interval at least
%     pause_pp_ratio times the median PP; Minnesota 'a fixed multiple of the
%     normal interval, + 10%', read as twice the interval minus 10 %) preceded
%     by two successively shorter PP intervals, or by one when only two PP
%     intervals precede the pause.
%   - P_before_dominant: P waves before at least no_p_share of the dominant
%     beats ('fewer than 15% of the QRS complexes are preceded by P waves',
%     MEANS); P_coupled_to_QRS: a P wave before at least coupled_share of the
%     dominant beats with a PR range within coupled_pr_range_ms.
%   - RR_regular, RR_irregular, RR_clustered: the RR range against
%     rr_irregular_tol_ms; clustered = one cluster of RR intervals (split at
%     gaps above rr_cluster_gap_ms) or a repeating pattern (bigeminy,
%     trigeminy); irregular = above the tolerance without such a pattern.
%     The pattern test takes its parameters (rr_cluster_gap_ms,
%     rr_max_clusters, rr_pattern_min_rr, rr_pattern_min_share,
%     rr_pattern_share) from atrial.params (those of atrial_activity_12lead),
%     or the defaults of atrial_activity_12lead when atrial carries no
%     params; the clusters use this function's own rr_cluster_gap_ms (both
%     80 ms by default, as in ecg-diagnosis).
%   - PVC_morphology ('none', 'unifocal', 'multifocal'), V_run_morphology
%     ('none', 'monomorphic', 'polymorphic', 'torsades', 'bidirectional': runs
%     of at least v_run_min_beats ventricular beats; torsades when the QRS
%     amplitude waxes and wanes by tdp_modulation and the main deflection
%     turns sign; bidirectional when the frontal QRS axis alternates by at
%     least bidirectional_axis_deg), short_coupled_PVC ('A PVC that interrupts
%     the T-wave of the preceding conducted beat', ESC 2022).
%   - chaotic_ventricular_activity / chaotic_deflections: false when most
%     beats are of the dominant shape with a high template correlation; true
%     when the deflections are irregular in morphology and timing above
%     tachy_bpm (ventricular fibrillation 'without discrete QRS complexes').
%   - paroxysmal_onset_or_termination: a run of at least three beats at
%     psvt_rate_bpm or faster that starts or ends inside the record, the RR
%     intervals outside it at least psvt_abrupt_ratio times the run's.
%   - T_wave_alternans: t_wave_alternans_index on consecutive usable dominant
%     beats; true when in a lead the alternans amplitude is at least twa_uv
%     (47 uV, the abnormal modified-moving-average value of Verrier et al.
%     2011) with an alternating share of at least twa_share.
%   - blocked_APC_count: the blocked (non-conducted) premature atrial beats,
%     'a premature P wave not followed by a QRS complex', counted on the
%     pauses (an RR at least blocked_pause_ratio times the median after a
%     dominant beat on time): a selected atrial event inside the pause that is
%     premature and not conducted, or a hidden atrial wave in the T window of
%     the beat before the pause (the QRS-T residual there at least
%     blocked_residual_ratio times the other beats' and at least
%     blocked_residual_min_uv). Only with discrete P waves; low sensitivity:
%     most blocked premature atrial beats are not found.
%
%   Thresholds that no cited source prints are marked as such in the
%   parameters.
%
%   Method. The rhythm is read from two event series: the atrial events (P
%   onsets of atrial_activity_12lead, with its type of atrial activity:
%   discrete P waves, flutter, fibrillation or none) and the ventricular beats
%   (R peaks, QRS onsets and classes of beat_classify_12lead). The stages, in
%   the order in which each needs the earlier ones:
%   1. RR regularity: the range of the RR intervals against
%      rr_irregular_tol_ms, their clusters, and repeating patterns (bigeminy,
%      trigeminy), which are organized rhythms and not irregular.
%   2. AV relation: av_conduction_pattern pairs the P onsets with the QRS
%      onsets of the beats that can be conducted (not ventricular, junctional,
%      paced or fusion beats). When more P waves than QRS complexes sit on a
%      regular atrial rhythm, it is judged again on the marched P waves, which
%      include the P waves hidden in a QRS-T complex.
%   3. Sinus origin: discrete P waves of one morphology before the dominant
%      beats, with a positive net P area in sinus_p_positive_leads (a sinus P
%      wave is upright in II; ectopic atrial P waves are negative in the
%      inferior leads). The area is measured on the average beat when its P
%      wave is time-locked to the QRS, else on the mean QRS-T residual over
%      the detected P waves.
%   4. Rhythm label, from the atrial activity, the QRS width, the rate, the AV
%      relation and the sinus origin; for a sinus rhythm, the PP range of
%      consecutive conducted sinus P waves separates sinus arrhythmia.
%   5. PP shortening before a pause (Minnesota 8-5-2).
%   6. Ventricular ectopy: PVC morphology from the QRS shape clusters, the
%      longest run of ventricular beats (monomorphic, polymorphic, torsades,
%      bidirectional), and short-coupled PVCs (QRS onset before the preceding
%      T end).
%   7. Organized or chaotic ventricular activity (ventricular fibrillation
%      has no discrete QRS complexes).
%   8. Paroxysmal onset or termination of a fast run.
%   9. T-wave alternans on consecutive usable dominant beats.
%   10. Blocked premature atrial beats, counted on the pauses after an on-time
%      dominant beat.
%   Every detection is [] when its inputs are missing; the counts are NaN
%   then.
%
% Syntax:
%   out = rhythm_analysis_12lead(delineation, fs, atrial=atrial, beats=beats)
%   out = rhythm_analysis_12lead(delineation, fs, atrial=atrial, beats=beats, Name=Value)
%
% Inputs:
%   delineation: The output struct of ecg_delineate_12lead; its ECG must
%       be in microvolts (uV): the absolute thresholds (*_uv, *_uV) are in uV.
%       A delineation built by hand must hold the beats (r_peaks and the
%       beats' points in named_points): the average beats and their points
%       are read only when it has beats
%   fs: Sampling frequency (Hz)
%   Name-Value options:
%   atrial: The output struct of atrial_activity_12lead on the same
%       delineation ([]: none)
%   beats: The output struct of beat_classify_12lead on the same delineation;
%       [] (default): nothing is examined
%   pr_range_ms: PR range of a conducting P wave (ms). Default: [80, 400]
%   pr_tol_ms: Two PR intervals within this are equal (ms). Default: 20
%   pp_tol_pct: Constant P rate tolerance (% of the mean PP). Default: 10
%   rr_irregular_tol_ms: RR range above which the RR intervals are irregular
%       (ms). Default: 120
%   dissociation_range_ms: Last-P-to-R range above which atria and ventricles
%       are dissociated (ms). Empirical (no published source). Default: 80
%   ratio_share: Share of the RR intervals with N P waves for an N:1 ratio
%       (unitless). Empirical (no published source). Default: 0.8
%   sinus_p_positive_leads: Leads where the sinus P wave is upright (cell or
%       string array). Default: {'II'}
%   sinus_arrhythmia_pp_pct, sinus_arrhythmia_pp_ms: PP range of sinus
%       arrhythmia (% of the mean PP; ms). Default: 10, 160
%   sinus_arrhythmia_rule: 'either' or 'both': sinus arrhythmia when the PP
%       range exceeds either limit (as printed) or both. Default: 'either'
%   march_edge_ms: No hidden P wave is inferred this near the record ends
%       (ms). Default: 100
%   march_rr_stat: 'median' or 'mean': RR statistic the marched atrial cycle
%       must be shorter than by more than pp_tol_pct for the AV relation to
%       be judged on the marched P waves (atrial_activity_12lead has a
%       parameter of the same name for its 'marched' evidence, and
%       march_select_rr_stat, default 'mean', for its selection of the events
%       on the march). Default: 'median'
%   tachy_bpm: Tachycardia rate (bpm). Default: 100
%   wide_qrs_ms: Wide dominant QRS (ms). Default: 120
%   flat_p_uv: A P wave in aVF smaller than this is flat (uV). Default: 25
%   sync_tol_ms: Constant distance of the blocked P waves from the preceding
%       QRS (ms). Empirical (no published source). Default: 40
%   pause_pp_ratio: A PP interval at least this many median PP is a pause
%       (unitless). Default: 1.8
%   no_p_share: P waves before at least this share of the dominant beats
%       (unitless). Default: 0.15
%   coupled_share: Share of the dominant beats with a coupled P wave
%       (unitless). Empirical (no published source). Default: 0.9
%   coupled_pr_range_ms: PR range of coupled P waves (ms). Empirical (no published
%       source). Default: 40
%   rr_cluster_gap_ms: RR intervals split into clusters at gaps above this
%       (ms). Default: 80
%   chaotic_dominant_share, chaotic_min_corr: Organized ventricular activity:
%       the dominant share of the beats and their median template correlation
%       (unitless). Empirical (no published source). Default: 0.5, 0.8
%   chaotic_min_beats: Fewest deflections for chaotic activity (count).
%       Empirical (no published source). Default: 5
%   tdp_min_beats: Fewest beats of torsades (count). Empirical (no published source).
%       Default: 5
%   tdp_modulation: Largest over smallest QRS amplitude of torsades
%       (unitless). Empirical (no published source). Default: 2
%   psvt_rate_bpm: Rate of a paroxysmal run (bpm; Emory PSVT 140-250).
%       Default: 140
%   psvt_abrupt_ratio: RR intervals outside the run at least this many times
%       the run's (unitless). Empirical (no published source). Default: 1.25
%   bidirectional_axis_deg: Beat-to-beat change of the frontal QRS axis of
%       bidirectional VT (deg). Default: 90
%   twa_uv: T-wave alternans amplitude (uV; Verrier et al. 2011). Default: 47
%   twa_share: Alternating share of T-wave alternans (unitless). Empirical
%       (no published source). Default: 0.8
%   twa_min_beats: Fewest usable dominant beats for T-wave alternans (count).
%       Empirical (no published source). Default: 8
%   capture_rr_ratio: RR ratio below which a beat in dissociation is a
%       capture beat (unitless): the premature RR ratio of
%       beat_classify_12lead (premature_ratio). Empirical (no published source).
%       Default: 0.9
%   pp_skip_ratio: A PP interval above this many median PP spans a skipped
%       beat (unitless). Default: 1.5
%   v_run_min_beats: Fewest ventricular beats of a run (count). Default: 3
%   blocked_pause_ratio: A pause: an RR interval at least this many median RR
%       (unitless). Empirical: chosen on PTB-XL against the GE 12SL statement
%       of blocked premature atrial complexes (18 records), with records of
%       premature atrial complexes, sinus arrhythmia, normal ECGs and Mobitz
%       block as controls; the test finds 5 of the 18 records. Default: 1.25
%   blocked_prev_ratio_min: The beat before the pause is on time: its own RR
%       at least this many median RR (unitless). Empirical, chosen with
%       blocked_pause_ratio. Default: 0.85
%   blocked_t_from_ms, blocked_t_to_ms: The T window of the beat before the
%       pause: from t_from after its R peak to t_to (ms) ... Default: 200, 520
%   blocked_t_before_next_ms: ... and at least this before the next R peak
%       (ms). Empirical, chosen with blocked_pause_ratio. Default: 160
%   blocked_residual_ratio: A hidden atrial wave: the largest residual RMS in
%       that window at least this many times the median of the other beats'
%       (unitless). Empirical, chosen with blocked_pause_ratio. Default: 1.5
%   blocked_residual_min_uv: ... and at least this (uV). Empirical, chosen
%       with blocked_pause_ratio. Default: 40
%   blocked_premature_pp_ratio: A visible blocked premature P wave comes at
%       most this many median PP after the previous one (unitless).
%       Empirical, chosen with blocked_pause_ratio. Default: 0.8
%   blocked_conduct_ms: ... with no QRS onset within this after it (ms).
%       Empirical, chosen with blocked_pause_ratio. Default: 350
%   blocked_min_beats: Fewest beats for the blocked premature atrial beats;
%       with fewer, blocked_APC_count is not examined (count). Four beats give
%       three RR intervals, the fewest whose median is still a normal RR when
%       one of them is the pause itself. Default: 4
%   p_residual_window_ms: Length of the QRS-T residual averaged from each
%       detected P onset for the net P areas when the P wave is not
%       time-locked (ms): about one P-wave duration (a P wave of 120 ms or
%       more is abnormal, Hancock et al. 2009), so that the area sums the P
%       wave and little of the PR segment after it. Default: 100
%   min_p_events: Fewest detected P waves for the mean residual P wave of the
%       net P areas, and fewest conducted sinus P waves for the PP intervals
%       of sinus arrhythmia (count): three give a mean P wave and two PP
%       intervals. Default: 3
%
% Outputs:
%   out: Struct, always the same fields; [] for a missing flag or label, NaN
%       for a missing count:
%       examined: False with fewer than two beats or without beat classes
%       rhythm: 'sinus', 'sinus_arrhythmia', 'ectopic_atrial',
%           'junctional_escape', 'supraventricular_tachycardia',
%           'ventricular_tachycardia', 'atrial_fibrillation', 'atrial_flutter',
%           'other' or []
%       sinus_origin, sinus_rhythm, sinus_P_wave: true, false or []
%       av_conduction: 'one_to_one', 'mobitz_I', 'mobitz_II',
%           'complete_block', 'other' or []
%       AV_dissociation: true, false or []
%       AV_conduction_ratio: '1:1', '2:1', '3:1', 'other' or []
%       P_before_dominant, P_coupled_to_QRS, blocked_P_in_median: true, false
%           or []
%       capture_beats: Capture beats in AV dissociation (NaN when not
%           supplied)
%       dropped_QRS: true, false or []
%       PR_before_drop: 'increasing', 'constant', 'none' or []
%       PP_shortening_before_pause: true, false or []
%       RR_clustered, RR_irregular, RR_regular: true, false or []
%       paroxysmal_onset_or_termination: true, false or []
%       PVC_morphology: 'none', 'unifocal', 'multifocal' or []
%       V_run_morphology: 'none', 'monomorphic', 'polymorphic', 'torsades',
%           'bidirectional' or []
%       short_coupled_PVC: A PVC interrupts the T wave of the preceding
%           conducted beat; false when that T wave is known to be absent; []
%           when its T end is not delineated
%       chaotic_deflections, chaotic_ventricular_activity: true, false or []
%       T_wave_alternans: true, false or []
%       blocked_APC_count: Blocked premature atrial beats (NaN when not
%           examined)
%       av: The output struct of av_conduction_pattern (1-based indexes), or []
%       p_polarity: Struct with fields areas (struct of the net P areas, uV s,
%           of I, II and aVF; NaN when not measured) and source ('average
%           beat', 'residual' or [])
%       marched_p: The AV relation was judged on the marched P waves
%
%   Errors: rhythm_analysis_12lead:sinus_arrhythmia_rule, for another
%   sinus_arrhythmia_rule; rhythm_analysis_12lead:march_rr_stat, for a
%   march_rr_stat other than 'median' or 'mean'.
%
% References:
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis, technical report (the Emory report), May 2016, unpublished:
%   sinus rhythm and arrhythmia, PSVT, VF, hidden P waves.
%   K. Zeppenfeld et al., 2022 ESC Guidelines for the management of patients
%   with ventricular arrhythmias and the prevention of sudden cardiac death,
%   Eur Heart J 2022;43:3997-4126. doi:10.1093/eurheartj/ehac262 (PVCs, VT,
%   torsades, VF, T-wave alternans).
%   J. A. Drezner et al., International criteria for electrocardiographic
%   interpretation in athletes: consensus statement, Br J Sports Med
%   2017;51:704-731. doi:10.1136/bjsports-2016-097331 (ectopic atrial P
%   waves).
%   F. M. Kusumoto et al., 2018 ACC/AHA/HRS Guideline on the evaluation and
%   management of patients with bradycardia and cardiac conduction delay,
%   Circulation 2019;140:e382-e482. doi:10.1161/CIR.0000000000000628 (AV
%   block, Table 3).
%   R. L. Verrier et al., Microvolt T-wave alternans physiological basis,
%   methods of measurement, and clinical utility: consensus guideline by
%   International Society for Holter and Noninvasive Electrocardiology, J Am
%   Coll Cardiol 2011;58:1309-1324. doi:10.1016/j.jacc.2011.06.029.
%   The Minnesota Code Classification System for Electrocardiographic
%   Findings, University of Minnesota School of Public Health, ECG Coding
%   Center, 2003 (8-5-1, 8-5-2; the P wave 'inverted or flat in aVF').
%   E. W. Hancock et al., AHA/ACCF/HRS recommendations for the
%   standardization and interpretation of the electrocardiogram, part V:
%   electrocardiogram changes associated with cardiac chamber hypertrophy, J
%   Am Coll Cardiol 2009;53:992-1002. doi:10.1016/j.jacc.2008.12.015 (P-wave
%   duration).
%   Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series
%   Electrocardiographs, DIR 80011564 Ver F, 2016 ('fewer than 15% of the QRS
%   complexes are preceded by P waves').
%   GE Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C,
%   2019 (the 'synchronous blocked P wave identified in the median complex').
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Sample slices clipped at sample 0 (a negative bound was counted from the end of the record) in the P
%         areas, the aVF P amplitude, the torsades test and the frontal QRS axis
%   2026: blocked_min_beats, p_residual_window_ms and min_p_events exposed as parameters (were module constants),
%         defaults unchanged
%   2026: Help text: the empirical defaults marked as such; the premature RR ratio no longer cites a vendor manual
%   2026: march_rr_stat ('median' default, or 'mean'): the RR statistic of the marched-P test (as
%         atrial_activity_12lead); av.p_of_beat of the Python version is NaN for a beat without a conducting P
%         wave (was -1), as here (OSET review)
%   2026: The RR-pattern parameters default to atrial_activity_12lead's (atrial12_constants
%         rr_pattern_defaults) instead of literal fallbacks; their sources documented
%   2026 (v5.1.0): The shape shares and cluster correlations of the chaotic-activity test are taken over the
%         complete beats (an incomplete beat of the delineation, beat_labels 0, has no shape cluster); help:
%         PP_shortening_before_pause needs one shortening when only two PP intervals precede the pause, as
%         the code always did (the help said at least two)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    delineation (1,1) struct
    fs (1,1) double
    opts.atrial = []
    opts.beats = []
    opts.pr_range_ms (1,2) double = [80.0, 400.0]
    opts.pr_tol_ms (1,1) double = 20.0
    opts.pp_tol_pct (1,1) double = 10.0
    opts.rr_irregular_tol_ms (1,1) double = 120.0
    opts.dissociation_range_ms (1,1) double = 80.0
    opts.ratio_share (1,1) double = 0.8
    opts.sinus_p_positive_leads = {'II'}
    opts.sinus_arrhythmia_pp_pct (1,1) double = 10.0
    opts.sinus_arrhythmia_pp_ms (1,1) double = 160.0
    opts.sinus_arrhythmia_rule {mustBeTextScalar} = 'either'
    opts.march_edge_ms (1,1) double = 100.0
    opts.march_rr_stat {mustBeTextScalar} = 'median'
    opts.tachy_bpm (1,1) double = 100.0
    opts.wide_qrs_ms (1,1) double = 120.0
    opts.flat_p_uv (1,1) double = 25.0
    opts.sync_tol_ms (1,1) double = 40.0
    opts.pause_pp_ratio (1,1) double = 1.8
    opts.no_p_share (1,1) double = 0.15
    opts.coupled_share (1,1) double = 0.9
    opts.coupled_pr_range_ms (1,1) double = 40.0
    opts.rr_cluster_gap_ms (1,1) double = 80.0
    opts.chaotic_dominant_share (1,1) double = 0.5
    opts.chaotic_min_corr (1,1) double = 0.8
    opts.chaotic_min_beats (1,1) double = 5
    opts.tdp_min_beats (1,1) double = 5
    opts.tdp_modulation (1,1) double = 2.0
    opts.psvt_rate_bpm (1,1) double = 140.0
    opts.psvt_abrupt_ratio (1,1) double = 1.25
    opts.bidirectional_axis_deg (1,1) double = 90.0
    opts.twa_uv (1,1) double = 47.0
    opts.twa_share (1,1) double = 0.8
    opts.twa_min_beats (1,1) double = 8
    opts.capture_rr_ratio (1,1) double = 0.9
    opts.pp_skip_ratio (1,1) double = 1.5
    opts.v_run_min_beats (1,1) double = 3
    opts.blocked_pause_ratio (1,1) double = 1.25
    opts.blocked_prev_ratio_min (1,1) double = 0.85
    opts.blocked_t_from_ms (1,1) double = 200.0
    opts.blocked_t_to_ms (1,1) double = 520.0
    opts.blocked_t_before_next_ms (1,1) double = 160.0
    opts.blocked_residual_ratio (1,1) double = 1.5
    opts.blocked_residual_min_uv (1,1) double = 40.0
    opts.blocked_premature_pp_ratio (1,1) double = 0.8
    opts.blocked_conduct_ms (1,1) double = 350.0
    opts.blocked_min_beats (1,1) double = 4
    opts.p_residual_window_ms (1,1) double = 100.0
    opts.min_p_events (1,1) double = 3
end
MS_PER_MIN = 60000.0;       % ms per min
% count: a pause and the PP intervals before it (Minnesota 8-5-2) need at least this many P waves
PP_PAUSE_MIN_P = 4;
V_CLASSES = {'ventricular_premature', 'ventricular_interpolated', 'ventricular_escape'};
NOT_CONDUCTED = [V_CLASSES, {'junctional_premature', 'junctional_escape', 'atrial_paced', 'ventricular_paced', ...
    'av_paced', 'biventricular_paced', 'fusion'}];
CONDUCTED_SUPRAVENTRICULAR = {'dominant', 'aberrant', 'atrial_premature'};
NO_P = {'fibrillation', 'flutter', 'none'};
c = detections_12lead_constants();
rule = char(opts.sinus_arrhythmia_rule);
p = struct('pp_tol_pct', opts.pp_tol_pct, 'rr_irregular_tol_ms', opts.rr_irregular_tol_ms, ...
    'sinus_p_positive_leads', {reshape(cellstr(string(opts.sinus_p_positive_leads)), 1, [])}, ...
    'sinus_arrhythmia_pp_pct', opts.sinus_arrhythmia_pp_pct, 'sinus_arrhythmia_pp_ms', opts.sinus_arrhythmia_pp_ms, ...
    'sinus_arrhythmia_rule', rule, 'march_edge_ms', opts.march_edge_ms, 'tachy_bpm', opts.tachy_bpm, ...
    'chaotic_dominant_share', opts.chaotic_dominant_share, 'chaotic_min_corr', opts.chaotic_min_corr, ...
    'chaotic_min_beats', opts.chaotic_min_beats, 'tdp_min_beats', opts.tdp_min_beats, ...
    'tdp_modulation', opts.tdp_modulation, 'min_p_events', opts.min_p_events, ...
    'p_residual_window_ms', opts.p_residual_window_ms, 'march_rr_stat', char(opts.march_rr_stat));
if ~any(strcmp(rule, {'either', 'both'}))
    error('rhythm_analysis_12lead:sinus_arrhythmia_rule', 'sinus_arrhythmia_rule: ''%s'' is not ''either'' or ''both''', ...
        rule);
end
if ~any(strcmp(p.march_rr_stat, {'median', 'mean'}))
    error('rhythm_analysis_12lead:march_rr_stat', 'march_rr_stat: ''%s'' is not ''median'' or ''mean''', ...
        p.march_rr_stat);
end
atrial = opts.atrial;
beats = opts.beats;
v = detections_12lead_view(delineation, fs);
% Fixed output: every detection [] (counts NaN) until a stage decides it.
det = struct('rhythm', [], 'sinus_origin', [], 'sinus_rhythm', [], 'sinus_P_wave', [], 'av_conduction', [], ...
    'AV_dissociation', [], 'AV_conduction_ratio', [], 'P_before_dominant', [], 'P_coupled_to_QRS', [], ...
    'blocked_P_in_median', [], 'capture_beats', NaN, 'dropped_QRS', [], 'PR_before_drop', [], ...
    'PP_shortening_before_pause', [], 'RR_clustered', [], 'RR_irregular', [], 'RR_regular', [], ...
    'paroxysmal_onset_or_termination', [], 'PVC_morphology', [], 'V_run_morphology', [], ...
    'short_coupled_PVC', [], 'chaotic_deflections', [], 'chaotic_ventricular_activity', [], ...
    'T_wave_alternans', [], 'blocked_APC_count', NaN);
out = assemble(false, det, [], struct('areas', areas_out(struct()), 'source', []), false);
nb = numel(v.beats);
if nb < 2 || isempty(beats) || ~isstruct(beats) || ~isfield(beats, 'beat_class') || numel(beats.beat_class) ~= nb
    return
end
% Inputs of the stages: the atrial events and evidence, the beat classes, the RR intervals and the width of the
% dominant QRS.
a = detections_12lead_atrial_state(atrial);
ap = struct();
if isstruct(atrial) && isfield(atrial, 'params') && isstruct(atrial.params)
    ap = atrial.params;
end
cls = beats.beat_class;
if ~iscell(cls), cls = cellstr(cls); end
cls = reshape(cls, 1, []);
activity = [];
merged = zeros(0, 3);
ev = struct();
if ~isempty(a)
    activity = a.activity;
    if ~isempty(a.merged), merged = a.merged; end
    if isstruct(a.evidence), ev = a.evidence; end
end
r = double([v.beats.r_peak]);
on = reshape(double(beats.qrs_onset), 1, []);
off = reshape(double(beats.qrs_offset), 1, []);
rr = rr_interval_series(r, v.fs);
dom = logical([v.beats.normal]);
hr = ecg_rate(mean(rr));
info = beats.info;
dom_qrs = info.dominant_qrs_ms;
wide = isfinite(dom_qrs) && dom_qrs >= opts.wide_qrs_ms;

% RR regularity
% a repeating pattern (bigeminy, trigeminy) is clustered and not irregular; the pattern test takes the
% parameters of atrial_activity_12lead
if numel(rr) >= 2
    rng = max(rr) - min(rr);
    cl = detections_12lead_rr_clusters(rr, opts.rr_cluster_gap_ms);
    q = atrial12_constants().rr_pattern_defaults; % atrial params, else their defaults
    for f = fieldnames(q)'
        q.(f{1}) = get_or(ap, f{1}, q.(f{1}));
    end
    patterned = detections_12lead_rr_patterned(rr, q.rr_cluster_gap_ms, q.rr_max_clusters, ...
        q.rr_pattern_min_rr, q.rr_pattern_min_share, q.rr_pattern_share);
    det.RR_clustered = numel(cl) == 1 || patterned;
    det.RR_regular = rng <= opts.rr_irregular_tol_ms;
    det.RR_irregular = rng > opts.rr_irregular_tol_ms && ~patterned;
end

% AV relation
% only beats that can be conducted from the atria are paired with P waves; flutter waves get a conduction ratio
% but no AV pattern (the AV detections below are made with discrete P waves only)
po = reshape(merged(:, 1), 1, []);
eligible = ~ismember(cls, NOT_CONDUCTED);
avc = [];
marched_p = false;
if is_one_of(activity, {'discrete_p', 'flutter'}) && numel(po) >= 2 && all(isfinite(on))
    kw = {'pr_range_ms', opts.pr_range_ms, 'pr_tol_ms', opts.pr_tol_ms, 'pp_tol_pct', opts.pp_tol_pct, ...
        'rr_tol_ms', opts.rr_irregular_tol_ms, 'dissociation_range_ms', opts.dissociation_range_ms, ...
        'ratio_share', opts.ratio_share};
    avc = av_conduction_pattern(po, on, v.fs, 'eligible', eligible, ...
        'pp_constant', truthy(get_or(ev, 'pp_constant', [])) || truthy(get_or(ev, 'repeating', [])), kw{:});
    [pm, has_pm] = rhythm12_marched_p(v, a, rr, p);
    if strcmp(activity, 'discrete_p') && ~isequal(avc.pattern, 'one_to_one') && has_pm
        % more P waves than QRS complexes on a regular atrial rhythm: the AV relation is judged on the marched
        % P waves (those on the rhythm, and those hidden in a QRS-T where the rhythm puts them)
        po = pm;
        marched_p = true;
        avc = av_conduction_pattern(po, on, v.fs, 'eligible', eligible, 'pp_constant', true, kw{:});
    end
    % in flutter only the ratio is read: 'AV conduction ratio (ratio of flutter waves to QRS complexes) is usually
    % fixed and an even number' (Emory report); the PR-based patterns below need discrete P waves (a flutter
    % wave has no PR)
    if ~isempty(avc.ratio)
        det.AV_conduction_ratio = avc.ratio;
    end
end
if ~isempty(avc) && strcmp(activity, 'discrete_p')
    if ~isempty(avc.pattern)
        det.av_conduction = avc.pattern;
    end
    if ~isempty(avc.dissociation)
        det.AV_dissociation = logical(avc.dissociation);
        if avc.dissociation
            % capture beats: premature supraventricular beats with a P wave during AV dissociation
            ratio = info.rr_ratio;
            has_p = logical(info.has_p);
            n = 0;
            for i = 2 : nb
                n = n + (isfinite(ratio(i)) && ratio(i) < opts.capture_rr_ratio && has_p(i) && ...
                    any(strcmp(cls{i}, CONDUCTED_SUPRAVENTRICULAR)));
            end
            det.capture_beats = double(n);
        else
            det.capture_beats = 0.0;
        end
    end
    % a dropped QRS: a blocked P wave that came on time (a blocked premature P wave is not AV block)
    dropped = false;
    for k = 1 : size(avc.drops, 1)
        dropped = dropped || avc.blocked_on_time(find(avc.blocked_p == avc.drops(k, 3), 1));
    end
    det.dropped_QRS = logical(dropped);
    if ~isempty(avc.pr_before_drop)
        det.PR_before_drop = avc.pr_before_drop;
    end
    if isequal(avc.ratio, '1:1')
        det.blocked_P_in_median = false;
    elseif isequal(avc.ratio, '2:1') && ~isempty(avc.blocked_p)
        % GE's 'synchronous blocked P wave in the median complex': the blocked P waves at a constant distance
        % from the preceding QRS onset
        d = zeros(1, 0);
        for j = avc.blocked_p
            k = sum(on < po(j));                % the last QRS onset before the P wave (0: none)
            if k >= 1
                d(end + 1) = (po(j) - on(k)) * c.ms_per_s / v.fs; %#ok<AGROW>
            end
        end
        det.blocked_P_in_median = numel(d) >= 2 && max(d) - min(d) <= opts.sync_tol_ms;
    end
elseif is_one_of(activity, NO_P)
    % no discrete P waves: no P wave can be blocked
    det.dropped_QRS = false;
    det.blocked_P_in_median = false;
end

% P waves and the dominant beats
% MEANS: 'fewer than 15% of the QRS complexes are preceded by P waves' is no P before the dominant beats
has_p = logical(info.has_p);
if ~isempty(activity) && any(dom)
    share = mean(has_p(dom));
    det.P_before_dominant = strcmp(activity, 'discrete_p') && share >= opts.no_p_share;
    prs = reshape(double(beats.pr_ms), 1, []);
    prd = prs(dom & has_p);
    det.P_coupled_to_QRS = strcmp(activity, 'discrete_p') && share >= opts.coupled_share && numel(prd) >= 2 && ...
        max(prd) - min(prd) <= opts.coupled_pr_range_ms;
end
% sinus origin: upright P waves of one morphology (consistent, time-locked or repeating at a fixed rate)
[pol, how] = rhythm12_p_polarity(v, a, p);
sinus_origin = [];
if is_one_of(activity, NO_P)
    sinus_origin = false;
elseif isequal(activity, 'discrete_p') && all(isfield(pol, p.sinus_p_positive_leads))
    upright = all(cellfun(@(lead) pol.(lead) > 0, p.sinus_p_positive_leads));
    consistent = truthy(get_or(ev, 'consistent', [])) || truthy(get_or(ev, 'locked', [])) || ...
        truthy(get_or(ev, 'repeating', []));
    sinus_origin = upright && consistent;
end
det.sinus_origin = sinus_origin;
% Minnesota sinus P wave: not inverted (negative deflection the larger) or flat (below flat_p_uv) in aVF
amp = rhythm12_p_amplitude_avf(v);
if is_one_of(activity, NO_P)
    det.sinus_P_wave = false;
elseif isequal(activity, 'discrete_p') && ~isempty(amp)
    det.sinus_P_wave = amp(1) >= opts.flat_p_uv && amp(1) >= amp(2);
end

% Rhythm label
% order: the atrial activity decides AF and flutter; a fast wide-QRS rhythm without 1:1 conduction is VT
% (ventricular origin, independent of the atria); then sinus or ectopic atrial origin of the P waves; without P
% waves a regular narrow QRS is junctional escape, or SVT above tachy_bpm
conducted_1to1 = ~isempty(avc) && isequal(avc.pattern, 'one_to_one');
rhythm = [];
if isequal(activity, 'fibrillation')
    rhythm = 'atrial_fibrillation';
elseif isequal(activity, 'flutter')
    rhythm = 'atrial_flutter';
elseif wide && hr > opts.tachy_bpm && ~conducted_1to1 && ~isempty(activity)
    rhythm = 'ventricular_tachycardia';
elseif isequal(activity, 'discrete_p') && ~isempty(sinus_origin)
    % sinus rhythm: sinus P waves conducted 1:1, or with second-degree block without dissociation
    if sinus_origin && ~isempty(avc) && ~truthy(avc.dissociation) && ...
            is_one_of(avc.pattern, {'one_to_one', 'mobitz_I', 'mobitz_II', 'other'})
        sel = ~isnan(avc.p_of_beat) & strcmp(cls, 'dominant');
        spo = po(avc.p_of_beat(sel));
        if numel(spo) >= opts.min_p_events
            pp = rr_interval_series(spo, v.fs, 'kind', 'events');
        else
            pp = zeros(1, 0);
        end
        % only consecutive conducted sinus P waves (an interval spanning a skipped beat is not a PP interval)
        if ~isempty(pp)
            pp = pp(pp < opts.pp_skip_ratio * median(pp));
        end
        if numel(pp) >= 2 && rhythm12_sinus_arrhythmia(pp, p)
            rhythm = 'sinus_arrhythmia';
        else
            rhythm = 'sinus';
        end
    elseif sinus_origin
        rhythm = 'other';               % sinus P waves with complete block or dissociation
    elseif ~wide && hr > opts.tachy_bpm
        rhythm = 'supraventricular_tachycardia';
    else
        rhythm = 'ectopic_atrial';
    end
elseif isequal(activity, 'none')
    if ~wide && truthy(det.RR_regular)
        if hr > opts.tachy_bpm
            rhythm = 'supraventricular_tachycardia';
        else
            rhythm = 'junctional_escape';
        end
    else
        rhythm = 'other';
    end
end
if ~isempty(rhythm)
    det.rhythm = rhythm;
    det.sinus_rhythm = any(strcmp(rhythm, {'sinus', 'sinus_arrhythmia'}));
end

% PP shortening before a pause (Minnesota 8-5-2)
% 'preceded by progressive shortening of P-P intervals': a pause (pause_pp_ratio median PP: 'a fixed multiple
% of the normal interval, + 10%', read as twice the interval minus 10 %) after two successively shorter PP
if numel(po) >= PP_PAUSE_MIN_P
    pp = rr_interval_series(po, v.fs, 'kind', 'events');
    med = median(pp);
    res = false;
    for k = find(pp >= opts.pause_pp_ratio * med)
        % two successive shortenings before the pause (one when k = 3, 1-based)
        if k >= 3 && pp(k - 1) < pp(k - 2) && (k < 4 || pp(k - 2) < pp(k - 3))
            res = true;
        end
    end
    det.PP_shortening_before_pause = res;
elseif is_one_of(activity, NO_P)
    det.PP_shortening_before_pause = false;
end

% Ventricular ectopy
% ESC 2022: unifocal PVCs have one QRS morphology (one shape cluster), multifocal several
labels = v.labels;
if numel(labels) ~= nb
    labels = ones(1, nb);                       % no clustering given: one cluster
end
vb = find(ismember(cls, {'ventricular_premature', 'ventricular_interpolated'}));
if isempty(vb)
    det.PVC_morphology = 'none';
elseif numel(unique(labels(vb))) == 1
    det.PVC_morphology = 'unifocal';
else
    det.PVC_morphology = 'multifocal';
end
% the longest run of ventricular beats: one shape is monomorphic; several are polymorphic, torsades when the
% complexes twist around the baseline, bidirectional when two shapes alternate beat to beat with the frontal
% axis turning by at least bidirectional_axis_deg
vflag = ismember(cls, V_CLASSES);
[rs, rn] = rhythm_runs(vflag);
keep = rn >= opts.v_run_min_beats;
rs = rs(keep);
rn = rn(keep);
if isempty(rs)
    det.V_run_morphology = 'none';
else
    [n, k] = max(rn);                           % the first longest run
    s = rs(k);
    idx = s : s + n - 1;
    types = labels(idx);
    if numel(unique(types)) == 1
        kind = 'monomorphic';
    else
        kind = 'polymorphic';
    end
    if strcmp(kind, 'polymorphic') && rhythm12_twisting(v, idx, on, off, p)
        kind = 'torsades';
    end
    if numel(unique(types)) == 2 && all(types(1 : end - 1) ~= types(2 : end))
        ax = cell(1, n);
        for k = 1 : n
            ax{k} = rhythm12_frontal_axis(v, on(idx(k)), off(idx(k)));
        end
        if ~any(cellfun(@isempty, ax))
            % a separation at exactly bidirectional_axis_deg (90 deg) is a tie decided at 1 ulp
            d = zeros(1, n - 1);
            for k = 1 : n - 1
                d(k) = ecg_axis_angle(ax{k + 1}, ax{k}, 'kind', 'separation');
            end
            if min(d) >= opts.bidirectional_axis_deg
                kind = 'bidirectional';
            end
        end
    end
    det.V_run_morphology = kind;
end
% short-coupled PVC: 'A PVC that interrupts the T-wave of the preceding conducted beat' (QRS onset before the
% preceding T end); [] when only PVCs without a preceding T end were seen
if isempty(vb)
    det.short_coupled_PVC = false;
else
    flags = zeros(1, 0);                        % per PVC: 1 true, 0 false, NaN unknown
    for i = vb
        if i == 1 || ~any(strcmp(cls{i - 1}, CONDUCTED_SUPRAVENTRICULAR))
            continue
        end
        prev = v.beats(i - 1).points;
        % unknown when the T end is not delineated (no field) or the QRS onset is missing: a value not measured is
        % kept apart from one measured as False
        if ~isfield(prev, 't_offset') || ~isfinite(on(i))
            flags(end + 1) = NaN; %#ok<AGROW>
            continue
        end
        t_off = prev.t_offset;
        if isempty(t_off)
            flags(end + 1) = 0; %#ok<AGROW>     % an absent T wave is not interrupted
        else
            flags(end + 1) = double(on(i) < t_off); %#ok<AGROW>
        end
    end
    if any(flags == 1)
        det.short_coupled_PVC = true;
    elseif isempty(flags) || all(flags == 0)
        det.short_coupled_PVC = false;
    end
end

% Organized ventricular activity
% discrete QRS complexes of a dominant shape rule VF out; chaotic only when both morphology and timing are
% irregular at a fast rate; neither ([]) in between
corr = v.cluster_corr;
if numel(corr) ~= nb
    corr = zeros(1, nb);
end
% the shape shares and correlations are taken over the complete beats (an incomplete beat, label 0, has no shape
% cluster and no correlation); the RR intervals and the rate are those of all the beats
cmp = labels >= 1;
if any(cmp) && mean(dom(cmp)) >= opts.chaotic_dominant_share && median(corr(dom)) >= opts.chaotic_min_corr
    det.chaotic_ventricular_activity = false;
    det.chaotic_deflections = false;
elseif rhythm12_chaotic(labels(cmp), corr(cmp), rr, hr, p)
    det.chaotic_ventricular_activity = true;
    det.chaotic_deflections = true;
end

% Paroxysmal onset / termination
% Emory PSVT: 'the beginning or end of the PSVT must be seen': a run at psvt_rate_bpm or faster whose
% neighboring RR intervals are all psvt_abrupt_ratio times longer (an abrupt, not a gradual, rate change)
fast = [false, rr <= MS_PER_MIN / opts.psvt_rate_bpm];
[rs, rn] = rhythm_runs(fast);
found = false;
for k = 1 : numel(rs)
    s = rs(k);
    n = rn(k);
    if n < 2                    % n fast RR intervals = n + 1 beats; a run of >= 3 beats needs >= 2 intervals
        continue
    end
    % the run's RR intervals end at its beats s .. s + n - 1 (1-based): rr(s - 1 : s + n - 2)
    run_rr = mean(rr(s - 1 : s + n - 2));
    before = rr(1 : s - 2);
    after = rr(s + n - 1 : end);
    if (~isempty(before) && min(before) >= opts.psvt_abrupt_ratio * run_rr) || ...
            (~isempty(after) && min(after) >= opts.psvt_abrupt_ratio * run_rr)
        found = true;
    end
end
det.paroxysmal_onset_or_termination = found;

% T-wave alternans
% on consecutive usable dominant beats only; the 47 uV threshold is the abnormal modified-moving-average value
% of Verrier et al. 2011
q_on = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats);
t_on = arrayfun(@(b) detections_12lead_number(b.points, 't_onset'), v.beats);
t_off = arrayfun(@(b) detections_12lead_number(b.points, 't_offset'), v.beats);
usable = reshape(logical(beats.usable), 1, []) & dom;
[amp_l, share_l, nbt] = t_wave_alternans_index(v.signals, v.fs, q_on, t_on, t_off, 'usable', usable, ...
    'min_beats', opts.twa_min_beats);
if nbt >= opts.twa_min_beats
    det.T_wave_alternans = any(amp_l >= opts.twa_uv & share_l >= opts.twa_share);
end

% Blocked premature atrial beats
q = struct('min_beats', opts.blocked_min_beats, 'pause_ratio', opts.blocked_pause_ratio, 'prev_ratio_min', opts.blocked_prev_ratio_min, ...
    't_from_ms', opts.blocked_t_from_ms, 't_to_ms', opts.blocked_t_to_ms, ...
    't_before_next_ms', opts.blocked_t_before_next_ms, 'residual_ratio', opts.blocked_residual_ratio, ...
    'residual_min_uv', opts.blocked_residual_min_uv, 'premature_pp_ratio', opts.blocked_premature_pp_ratio, ...
    'conduct_ms', opts.blocked_conduct_ms);
det.blocked_APC_count = rhythm12_blocked_apc(v, a, cls, q);
out = assemble(true, det, avc, struct('areas', areas_out(pol), 'source', how), marched_p);
end

function out = assemble(examined, det, av, p_polarity, marched_p)
% assemble - The output struct in the field order of the Python version:
% examined, the detections of det, av, p_polarity and marched_p.
out = struct('examined', examined);
for f = fieldnames(det)'
    out.(f{1}) = det.(f{1});
end
out.av = av;
out.p_polarity = p_polarity;
out.marched_p = marched_p;
end

function s = areas_out(pol)
% areas_out - The net P areas for the output: one field per lead I, II and
% aVF (uV s), NaN for a lead not measured.
s = struct();
for lead = {'I', 'II', 'aVF'}
    if isfield(pol, lead{1})
        s.(lead{1}) = double(pol.(lead{1}));
    else
        s.(lead{1}) = NaN;
    end
end
end

function x = get_or(s, name, default)
% get_or - The field name of the struct s, or default when s is not a struct
% or has no such field (dict.get of the Python version).
if isstruct(s) && isfield(s, name)
    x = s.(name);
else
    x = default;
end
end

function tf = truthy(x)
% truthy - True when an optional flag is given and true ([] is unknown, hence
% false), as the Python version tests an optional flag.
tf = ~isempty(x) && all(logical(x(:)));
end

function tf = is_one_of(x, set)
% is_one_of - True when the label x (char) is one of the labels of set; []
% (an unknown label) is none of them.
tf = ischar(x) && any(strcmp(x, set));
end
