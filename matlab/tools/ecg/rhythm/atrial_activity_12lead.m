function out = atrial_activity_12lead(delineation, fs, opts)
% atrial_activity_12lead - Atrial activity of a delineated 12-lead ECG: every atrial event (P, F or f wave, conducted or not), the type of atrial activity (discrete P waves, flutter, fibrillation or none), its cycle, and the atrial detections (flutter waves, irregular atrial activity, one P morphology, varying P axis, the P-wave class).
%
%   Signal model: the ECG of an atrial lead is the sum of a ventricular
%   component (QRS-T, repeating with the beat's shape cluster), an atrial
%   component (discrete P waves, flutter F waves or fibrillatory f waves) and
%   noise. Canceling the ventricular component leaves a residual where the
%   atrial activity can be read whether or not a QRS follows it: its events
%   (time domain) and its organization (frequency domain) together decide the
%   type of atrial activity.
%
%   The stages of the method:
%   1. QRS-T cancellation (qrst_cancel_template) on the leads where atrial
%      activity is best seen, 'V1, V2, II, III, aVF' (Fatemi, Emory report),
%      with the delineation's shape clusters and per-beat points. The QRS of
%      every beat is masked (to mask_post_ms after its offset), since its
%      cancellation residue is not atrial.
%   2. Atrial peaks (atrial_peak_detect) on the residual, the threshold
%      referred to the P waves the delineation found in its dominant beats,
%      the onset from the P template of the average beat. The candidate atrial
%      events are the dominant beats' own P waves plus the detected peaks that
%      are not one of them (merge_ms), each with its correlation to the P
%      template (or, without a time-locked P wave, to the median of the
%      events).
%   3. Spectrum (atrial_activity_spectrum): dominant frequency and
%      organization index (Everett et al. 2001; Bollmann et al. 2006) of the
%      most organized atrial lead.
%   4. Type of atrial activity, in this order (the first that holds):
%      - flutter: 'Rapid regular atrial undulations ... usually at a rate of
%        240-340 bpm' (Emory; the band used is the widest printed one,
%        flutter_rate_bpm): an organized residual (OI >= flutter_oi_min)
%        whose dominant frequency lies in the band, or atrial waves at that
%        rate with a constant cycle, or a residual that repeats itself at one
%        atrial cycle in the band (flutter_cycle_corr_min; flutter with fixed
%        or variable block), or 2:1 flutter (one F wave hidden in every
%        ST-T): a regular ventricular rhythm at half a rate in the band whose
%        atrial leads, QRS masked, repeat at half the RR interval
%        (flutter_half_corr_min, masked_lag_correlation), unless the
%        organized residual runs at the ventricular rate;
%      - discrete_p: P waves time-locked to the QRS (the average beat keeps
%        its P wave: the delineation's P-wave synchrony >= p_sync_min), or P
%        waves of one morphology repeating at one rate below the flutter band
%        ('P waves with a constant rate'; robust to a P wave hidden in a QRS;
%        or on the regular atrial rhythm marched out through them,
%        atrial_rhythm_march), numbering at least discrete_min_p_share of the
%        QRS complexes; with AF-irregular RR intervals a time-locked P wave
%        counts only when at least af_coupled_share_max of the dominant beats
%        have one at a fixed PR;
%      - fibrillation: 'irregular R-R intervals ..., absence of distinct P
%        waves, and irregular atrial activity' (Joglar et al. 2024, Table 4):
%        no distinct P waves and an RR range above rr_irregular_tol_ms, large
%        successive differences (af_nrmssd_min) and no repeating pattern;
%      - none: no distinct P waves and a regular ventricular rhythm.
%   5. The atrial events of discrete P activity (atrial_event_select,
%      select_p): the P wave of every beat, and beyond those only the events
%      on the marched atrial rhythm faster than the ventricles or matching the
%      P template outside the QRS-T complexes (non-conducted P waves); a P
%      wave in an ST-T (residue of the cancellation) or of an incomplete last
%      beat is not an atrial event. The fiducial of an event is its P onset.
%      A dominant beat still without a P wave gets a second, local search at
%      the median PR (select_fill).
%   6. The atrial detections from the type and the events: flutter waves,
%      organized atrial activity, the number of atrial waves that are not the
%      P wave of a beat, irregular atrial activity, one P morphology, a
%      varying P axis, the P-wave class of lead II and an unobserved P wave of
%      the first beat.
%
%   The points read are the delineator's own (named_points.own, before the
%   Bayesian fusion): the fused P points can lose non-conducted P waves. The
%   signal is the delineation's filtered ECG (uV). Thresholds that no cited
%   source prints are chosen on PTB-XL 500 Hz records.
%
%   Limits: with fewer than two beats the record is not examined: every
%   detection is missing, P_waves included (edge_beat_p_unobserved too,
%   unless min_atrial_events is below 2). Junctional, buried
%   and retrograde P waves are not classed; the atrial cycle is given for
%   flutter and fibrillation only.
%
% Syntax:
%   out = atrial_activity_12lead(delineation, fs)
%   out = atrial_activity_12lead(delineation, fs, Name=Value)
%
% Inputs:
%   delineation: The output struct of ecg_delineate_12lead (1-based indexes);
%       its ECG must be in microvolts (uV): the absolute thresholds (*_uv,
%       e.g. abs_th_uv, p_class_min_uv) are in uV. A delineation built by hand
%       must hold the beats (r_peaks and the beats' points in named_points):
%       the average beats and their points are read only when it has beats
%   fs: Sampling frequency (Hz)
%   Name-Value options:
%   pacing: The output of pacing_analysis_12lead ([]: none): with fewer than
%       rr_min_nn dominant-to-dominant RR intervals, the RR irregularity is
%       judged on the intervals between unpaced beats. Default: []
%   band_hz: Band of the atrial peaks (Hz; Martinez et al. 2004).
%       Default: [1 15]
%   rel_th, noise_k: Threshold of the atrial peaks: share of the reference P
%       amplitude, and multiple of the envelope noise (unitless;
%       atrial_peak_detect). Empirical: chosen on PTB-XL 500 Hz records (no
%       grid, record set or criterion recorded). Default: 0.35, 2.5
%   abs_th_uv: Smallest atrial peak (uV). Empirical: chosen on PTB-XL 500 Hz
%       records (no grid, record set or criterion recorded). Default: 15
%   refractory_ms: Refractory period of the atrial waves (ms; 400 per minute,
%       above the flutter band). Default: 150
%   mask_post_ms: The QRS residual is masked to this after the QRS offset
%       (ms). Empirical: chosen on PTB-XL 500 Hz records (no grid, record set
%       or criterion recorded). Default: 40
%   merge_ms: A detected peak within this of a beat's P wave is that P wave
%       (ms). Default: 60
%   flutter_rate_bpm: Flutter band of the atrial rate (bpm; the widest
%       printed, 'rates between 220 and 400'). Default: [220 400]
%   flutter_oi_min: Organization index of a flutter residual (unitless; AF
%       0.33-0.55, flutter 0.75-0.97 on PTB-XL). Default: 0.65
%   flutter_oi_locked_min: The same when the P wave of the average beat is
%       time-locked (unitless). Empirical (no record). Default: 0.9
%   flutter_rel_power_min: Residual band power over the ECG band power of a
%       flutter residual (unitless). Empirical (no record). Default: 0.05
%   pp_constant_tol_pct: A constant atrial cycle varies by at most this
%       percentage of its mean (%; 'varies by < 0.16sec or < 10%').
%       Default: 10
%   rr_irregular_tol_ms: RR range above which the RR intervals are irregular
%       (ms). Default: 120
%   p_sync_min: P-wave synchrony from which the P wave of the average beat is
%       time-locked (unitless; as ecg_delineate_12lead). Default: 0.5
%   local_p_noise_k: Threshold of a local P search over the envelope noise
%       (unitless). Empirical (no record). Default: 1.5
%   p_consistent_corr, p_consistent_share: One P morphology: correlation
%       with the P template, and the share of P waves that reach it
%       (unitless). Empirical (no record). Default: 0.8, 0.8
%   discrete_min_p: Fewest items for discrete P activity (count): PP
%       intervals of repeating P waves (3 intervals are 4 P waves), atrial
%       events of the one-morphology test and of the detected-P count, beats
%       with a P wave for the second look. Empirical (no record). Default: 3
%   repeat_tol_pct: Tolerance of a repeating PP interval (%). Empirical (no
%       record). Default: 15
%   repeat_share: Share of PP intervals that repeat (unitless). Empirical
%       (no record). Default: 0.7
%   self_window_ms: P-wave window of the self template without an
%       average-beat P wave (ms). Default: 120
%   p_self_consistent_corr, p_self_consistent_share: One morphology against
%       the self template (unitless). Empirical (no record). Default: 0.7, 0.7
%   fib_requires_irregular_rr: Fibrillation needs irregular RR intervals
%       (Joglar et al. 2024); false: no distinct P waves suffice.
%       Default: true
%   af_nrmssd_min: Smallest RMS of successive RR differences over the mean
%       RR of fibrillation (unitless; PTB-XL AF records 0.11-0.55, sinus
%       records below 0.1). Default: 0.1
%   af_coupled_share_max: With irregular RR intervals, a time-locked P wave
%       counts only when at least this share of the dominant beats has one at
%       a fixed PR (unitless). Default: 0.7
%   rr_min_nn: Fewest dominant-to-dominant RR intervals; with fewer, the
%       intervals between unpaced beats (count). Default: 4
%   discrete_min_p_share: Detected P waves (not time-locked) number at least
%       this share of the QRS complexes (unitless). Empirical (no record).
%       Default: 0.5
%   flutter_half_corr_min: Correlation at half the RR interval of 2:1
%       flutter (unitless; PTB-XL 2:1 flutter 0.5-0.9, sinus tachycardia at
%       most 0.31). Default: 0.5
%   flutter_half_band_hz: Band of the lag correlations (Hz). Default: [3 15]
%   flutter_cycle_corr_min: Correlation of the residual at one atrial cycle
%       of flutter (unitless; []: off). Default: 0.65
%   march: March out the atrial rhythm through the events
%       (atrial_rhythm_march). Default: true
%   hide_pre_ms: A P wave may be hidden from this before a QRS onset (ms).
%       Empirical (no record). Default: 20
%   hide_t_ms: ... to the beat's T offset, or the QRS onset + hide_t_ms
%       without one (ms). Default: 450
%   march_pp_range_ms: Range of the marched atrial cycle (ms).
%       Default: [300 2000]
%   march_rr_stat: 'median' or 'mean': RR statistic the marched atrial
%       cycle is compared with in the 'marched' evidence of discrete atrial
%       activity (cycle at most (1 + pp_constant_tol_pct/100) times it). The
%       median is robust to a pause or a premature beat. The selection of the
%       events on the march has its own statistic, march_select_rr_stat.
%       Default: 'median'
%   af_coupled_tol_ms: PR tolerance of a coupled P wave (ms). Empirical (no
%       record). Default: 40
%   rr_cluster_gap_ms: RR intervals split into clusters at gaps above this
%       (ms). Default: 80
%   rr_max_clusters: Most clusters of a repeating RR pattern (count).
%       Empirical (no record). Default: 2
%   rr_pattern_share: Share of the positions at which the cluster labels
%       repeat (unitless). Empirical (no record). Default: 0.8
%   rr_pattern_min_share: Every cluster of a pattern holds at least this
%       share of the intervals (unitless; trigeminy: 1/3). Default: 0.25
%   select_p: Select the atrial events of discrete P activity
%       (atrial_event_select); false: every candidate is an atrial event.
%       Default: true
%   select_corr_min: Correlation of a non-conducted P wave with the P
%       template (unitless); []: p_consistent_corr with the average beat's
%       template, p_self_consistent_corr without. Default: []
%   select_pr_range_ms: PR range of the P wave of a beat (ms).
%       Default: [80 400]
%   select_pr_tol_ms: PR tolerance of the selection (ms). Empirical (no
%       record). Default: 40
%   select_edge_ms: A P wave whose QRS would not end this long before the
%       record end is dropped (ms). Default: 0
%   select_hidden_corr_min: Correlation of a candidate inside a QRS-T kept by
%       its morphology (unitless). Empirical (no record). Default: 0.85
%   select_rhythm_corr_min: Correlation of a candidate on the marched rhythm
%       (unitless). Default: 0.6
%   marched_consistent_rhythm_corr: One P morphology on an accepted march is
%       judged at select_rhythm_corr_min. Default: true
%   select_fill: Look again for the P wave of a dominant beat without one.
%       Default: true
%   select_fill_edge_ms: Not within this of the record start (ms).
%       Default: 100
%   select_default_qrs_ms: QRS duration of the selection when the global QRS
%       points are missing (ms). Default: 100
%   local_p_mask_guard_s: A local P peak within this of the QRS mask is not a
%       P wave (s). Empirical (no record). Default: 0.02
%   local_p_onset_max_s: The onset of a local P wave lies at most this before
%       its peak (s). Default: 0.08
%   local_p_onset_frac: The onset is where the envelope falls below this
%       times the peak (unitless). Empirical (no record). Default: 0.3
%   repeat_base_ratio: The repeating cycle is the median of the PP intervals
%       below this times their median (unitless). Default: 1.5
%   af_coupled_pr_max_ms: Longest PR counted as coupled (ms). Default: 400
%   rr_pattern_min_rr: A repeating RR pattern needs at least this many RR
%       intervals (count). Default: 4
%   flutter_half_min_beats: The 2:1 flutter test needs at least this many
%       beats (count). Empirical (no record). Default: 4
%   hide_lead_in_s: R peak to QRS onset of a beat without its own onset (s).
%       Default: 0.05
%   select_fill_extend_s: The second look searches this far beyond the PR
%       window (s). Default: 0.04
%   peak_flutter_min_waves: Fewest detected atrial waves for flutter from
%       their rate (count). Empirical (no record). Default: 4
%   p_class_min_uv: Smallest P deflection in lead II that has a polarity (uV;
%       the CSE minimum wave). Default: 20
%   p_notch_params: Overrides of the p_wave_notches defaults for the notched
%       P-wave class (struct; []: none). Default: []
%   p_axis_vary_deg: Robust range (between the p_axis_percentiles) of the
%       per-beat P axes counted as varying (deg). Empirical (no record).
%       Default: 60
%   p_axis_percentiles: Percentiles of the per-beat P axes between which
%       their range is measured (%). The default drops the extreme 10 % of
%       the beats on each side: one outlier beat per side in a 10-beat
%       record. Default: [10 90]
%   p_corr_lag_ms: Best-lag range of the correlation of an atrial event with
%       the P template (ms), absorbing the onset error of the event. The
%       default equals the per-beat P lag of ecg_delineate_12lead
%       (beat_lag_ms.p) and the 20 ms PR tolerance of a constant PR (pr_tol_ms
%       of rhythm_analysis_12lead). Default: 20
%   min_atrial_events: Fewest atrial events (or beats, or P axes) for the
%       self template, the march, the irregularity flag, the P-axis test and
%       edge_beat_p_unobserved (count). Three is the smallest set whose median
%       tolerates one outlier and that gives two intervals to compare.
%       Default: 3
%   march_select_rr_stat: 'mean' or 'median': RR statistic of the selection
%       of the events on the march: the candidates on the marched rhythm are
%       kept when its cycle is below (1 - pp_constant_tol_pct/100) times this
%       statistic of the RR intervals (ms), i.e. when the atria are faster
%       than the ventricles. The mean RR is the record length per QRS
%       complex, so the test reads 'P:QRS ratio > 1; more P waves than QRS
%       complexes' (Emory report, Wenckebach). The median RR of a Wenckebach
%       sequence is one of its conducted RR intervals: with a PP of 800 ms,
%       0.9 x median RR is 774 ms for a 5:4 sequence (the march is rejected
%       and the blocked P waves are dropped) and 0.9 x mean RR is 884 ms.
%       'median' is the behavior of OSET 5.0.0 (where march_rr_stat set both
%       tests); it is robust to one pause. Default: 'mean'
%
% Outputs:
%   out: Struct, always the same fields; [] for a missing flag or class, NaN
%       for a missing number. Samples are 1-based (record axis), beats and
%       rows 1-based.
%       examined: False with fewer than two beats (every detection is then
%           missing)
%       p_waves: 1 x n onset of every atrial event: P waves conducted or not,
%           or the flutter / fibrillatory waves
%       atrial_activity: 'discrete_p', 'flutter', 'fibrillation', 'none' or []
%       atrial_cycle_ms: Atrial cycle of flutter and fibrillation (ms,
%           rounded to 0.1; NaN otherwise)
%       flutter_waves, organized_atrial_activity: Flutter; discrete P waves
%           (true, false or [])
%       flutter_fib_indicator_count: Detected atrial waves that are not the P
%           wave of a beat (0 in discrete P activity; NaN when not classified)
%       atrial_activity_irregular: Fibrillation, or atrial waves at no
%           constant or repeating rate ([] with fewer than
%           min_atrial_events events)
%       consistent_p_morphology: The P waves of discrete P activity are of one
%           morphology (false without P waves; [] when not judged)
%       p_axis_varies: The frontal P axis varies from beat to beat by more
%           than p_axis_vary_deg (true, false or [])
%       P_waves: The P-wave class: 'normal', 'inverted', 'notched', 'none' (no
%           P waves) or []
%       edge_beat_p_unobserved: The first beat's P wave lies before the record
%           start (true, false or [])
%       events, candidates: The selected and the candidate atrial events,
%           struct with 1 x n fields onset (sample), corr (correlation with
%           the P template, NaN unknown) and from_beat (logical: the P wave of
%           a beat). When a selection ran (discrete P activity with select_p),
%           candidates is the list the selection judged: the merged candidates
%           plus the P wave of a non-dominant beat that no candidate lies
%           near, in the order of selection. A P wave found by the second look
%           (select_fill) is in events only: it is not a candidate and has no
%           reason.
%       beat_p: The P waves of the dominant beats, struct with 1 x m fields
%           beat (beat index), onset and peak (samples, rounded half away from
%           zero)
%       evidence: The quantities behind the decision, a fixed field set:
%           locked, p_sync, pp_constant, repeating, atrial_rate_bpm,
%           spec_flutter, peak_flutter, consistent, rr_range_ms, rr_nrmssd,
%           rr_patterned, df_hz, oi, rel_power, marched, march_cycle_ms,
%           half_cycle_corr, cycle_self_corr, flutter_cycle, flutter_2_to_1,
%           coupled_share, locked_overridden (a missing number NaN, a missing
%           flag [])
%       spectrum: df_hz (Hz), oi and rel_power of the most organized atrial
%           lead (NaN when none), lead (char, [] when none) and per_lead (a
%           field per atrial lead: [df_hz, oi, rel_power])
%       march: The output of atrial_rhythm_march on the candidates, or []
%       selection: 1 x candidates cell of the reasons of atrial_event_select,
%           one per entry of candidates (same order), or [] (no selection)
%       analysis: For beat_classify_12lead and rhythm_analysis_12lead: leads
%           (1 x k cell, the atrial leads), rows (1 x k, their rows in
%           delineation.leads), residual (k x samples, the QRS-T residual),
%           mask (1 x samples logical, the masked QRS), peaks (1 x K atrial
%           peaks), info (the info of atrial_peak_detect), template (k x
%           samples, the P template of the average beat, or []) and
%           template_points (1 x 3 [P onset, peak, offset] in the template,
%           or []); every one [] (leads {}) when not examined
%       params: Struct of the parameters used (the option names; pacing left
%           out)
%
%   Errors: atrial_activity_12lead:march_rr_stat, for a march_rr_stat or a
%   march_select_rr_stat other than 'median' or 'mean'; the errors of detections_12lead_view and of
%   the functions called.
%
% References:
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis, technical report (the Emory report), May 2016, unpublished:
%   leads of atrial activity, flutter rate, sinus rhythm, hidden P waves.
%   J. A. Joglar et al., 2023 ACC/AHA/ACCP/HRS Guideline for the Diagnosis
%   and Management of Atrial Fibrillation, Circulation 2024;149:e1-e156.
%   doi:10.1161/CIR.0000000000001193 (Table 4).
%   T. H. Everett et al., Assessment of global atrial fibrillation
%   organization to optimize timing of atrial defibrillation, Circulation
%   2001;103:2857-2861. doi:10.1161/01.CIR.103.23.2857.
%   A. Bollmann et al., Analysis of surface electrocardiograms in atrial
%   fibrillation: techniques, research, and clinical applications, Europace
%   2006;8:911-926. doi:10.1093/europace/eul113.
%   J. P. Martinez et al., A wavelet-based ECG delineator: evaluation on
%   standard databases, IEEE Trans Biomed Eng 2004;51:570-581.
%   doi:10.1109/TBME.2003.821031 (the 1-15 Hz band of the P waves).
%   S. Dash, K. H. Chon, S. Lu, E. A. Raeder, Automatic real time detection
%   of atrial fibrillation, Ann Biomed Eng 2009;37:1701-1709.
%   doi:10.1007/s10439-009-9740-z (the RMS of successive RR differences over
%   the mean RR).
%   CSE Working Party, Recommendations for measurement standards in
%   quantitative electrocardiography, Eur Heart J 1985;6:815-825 (the minimum
%   wave), doi:10.1093/oxfordjournals.eurheartj.a061766.
%   Philips, DXL ECG Algorithm Physician's Guide, 453564106411 Rev J, 2025
%   (WPACE: 'varying PR interval & P axis').
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The hidden-P window and the P waves of the P axis and of the P class are clipped at the record start
%   2026: p_axis_percentiles, p_corr_lag_ms and min_atrial_events are parameters (defaults unchanged); the
%         empirical defaults are marked as such in the help; discrete_min_p counts PP intervals
%   2026: march_rr_stat ('median' default, or 'mean') is the RR statistic of both tests of a marched atrial rhythm
%         faster than the ventricles (the selection used the mean RR); evidence oi and rel_power hold the spectrum's
%         values (NaN when missing; the 0 that replaces a missing value stays inside the flutter test) (OSET review)
%   2026 (v5.1.0): march_select_rr_stat ('mean' default, or 'median'): the RR statistic of the selection of the
%         events on the march has its own parameter. 'More P waves than QRS complexes' compares the atrial cycle
%         with the mean RR; the median RR of a Wenckebach sequence longer than 4:3 is below the PP interval, and
%         the blocked P waves were dropped (5.0.0: the median of march_rr_stat; pass 'median' for it).
%         march_rr_stat keeps its 'median' default for the 'marched' evidence
%   2026 (v5.1.0): With a selection, candidates is the list the selection judged (the merged candidates plus the
%         P waves of non-dominant beats added by the selection), so that selection{i} is the reason of
%         candidates.onset(i) (the reasons could be longer than, and shifted against, the candidates); help: with
%         fewer than two beats every detection is missing (P_waves was said to be supplied; the call that could
%         only return [] is removed); a delineation without beats gives no average beats (help); help: evidence
%         oi and rel_power are NaN when the spectrum gives none (the Outputs text still said 0)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    delineation (1,1) struct
    fs (1,1) double {mustBePositive}
    opts.pacing = []
    opts.band_hz (1,2) double = [1.0 15.0]
    opts.rel_th (1,1) double = 0.35
    opts.noise_k (1,1) double = 2.5
    opts.abs_th_uv (1,1) double = 15.0
    opts.refractory_ms (1,1) double = 150.0
    opts.mask_post_ms (1,1) double = 40.0
    opts.merge_ms (1,1) double = 60.0
    opts.flutter_rate_bpm (1,2) double = [220.0 400.0]
    opts.flutter_oi_min (1,1) double = 0.65
    opts.flutter_oi_locked_min (1,1) double = 0.9
    opts.flutter_rel_power_min (1,1) double = 0.05
    opts.pp_constant_tol_pct (1,1) double = 10.0
    opts.rr_irregular_tol_ms (1,1) double = 120.0
    opts.p_sync_min (1,1) double = 0.5
    opts.local_p_noise_k (1,1) double = 1.5
    opts.p_consistent_corr (1,1) double = 0.8
    opts.p_consistent_share (1,1) double = 0.8
    opts.discrete_min_p (1,1) double = 3
    opts.repeat_tol_pct (1,1) double = 15.0
    opts.repeat_share (1,1) double = 0.7
    opts.self_window_ms (1,1) double = 120.0
    opts.p_self_consistent_corr (1,1) double = 0.7
    opts.p_self_consistent_share (1,1) double = 0.7
    opts.fib_requires_irregular_rr (1,1) logical = true
    opts.af_nrmssd_min (1,1) double = 0.1
    opts.af_coupled_share_max (1,1) double = 0.7
    opts.rr_min_nn (1,1) double = 4
    opts.discrete_min_p_share (1,1) double = 0.5
    opts.flutter_half_corr_min (1,1) double = 0.5
    opts.flutter_half_band_hz (1,2) double = [3.0 15.0]
    opts.flutter_cycle_corr_min {mustBeNumeric} = 0.65
    opts.march (1,1) logical = true
    opts.hide_pre_ms (1,1) double = 20.0
    opts.hide_t_ms (1,1) double = 450.0
    opts.march_pp_range_ms (1,2) double = [300.0 2000.0]
    opts.march_rr_stat {mustBeTextScalar} = 'median'
    opts.af_coupled_tol_ms (1,1) double = 40.0
    opts.rr_cluster_gap_ms (1,1) double = 80.0
    opts.rr_max_clusters (1,1) double = 2
    opts.rr_pattern_share (1,1) double = 0.8
    opts.rr_pattern_min_share (1,1) double = 0.25
    opts.select_p (1,1) logical = true
    opts.select_corr_min {mustBeNumeric} = []
    opts.select_pr_range_ms (1,2) double = [80.0 400.0]
    opts.select_pr_tol_ms (1,1) double = 40.0
    opts.select_edge_ms (1,1) double = 0.0
    opts.select_hidden_corr_min (1,1) double = 0.85
    opts.select_rhythm_corr_min (1,1) double = 0.6
    opts.marched_consistent_rhythm_corr (1,1) logical = true
    opts.select_fill (1,1) logical = true
    opts.select_fill_edge_ms (1,1) double = 100.0
    opts.select_default_qrs_ms (1,1) double = 100.0
    opts.local_p_mask_guard_s (1,1) double = 0.02
    opts.local_p_onset_max_s (1,1) double = 0.08
    opts.local_p_onset_frac (1,1) double = 0.3
    opts.repeat_base_ratio (1,1) double = 1.5
    opts.af_coupled_pr_max_ms (1,1) double = 400.0
    opts.rr_pattern_min_rr (1,1) double = 4
    opts.flutter_half_min_beats (1,1) double = 4
    opts.hide_lead_in_s (1,1) double = 0.05
    opts.select_fill_extend_s (1,1) double = 0.04
    opts.peak_flutter_min_waves (1,1) double = 4
    opts.p_class_min_uv (1,1) double = 20.0
    opts.p_notch_params = []
    opts.p_axis_vary_deg (1,1) double = 60.0
    opts.p_axis_percentiles (1,2) double = [10 90]
    opts.p_corr_lag_ms (1,1) double = 20.0
    opts.min_atrial_events (1,1) double = 3
    opts.march_select_rr_stat {mustBeTextScalar} = 'mean'
end
k0 = atrial12_constants();
pacing = opts.pacing;
p = rmfield(opts, 'pacing');
p.march_rr_stat = char(p.march_rr_stat);
if ~any(strcmp(p.march_rr_stat, {'median', 'mean'}))
    error('atrial_activity_12lead:march_rr_stat', 'march_rr_stat: ''%s'' is not ''median'' or ''mean''', ...
        p.march_rr_stat);
end
p.march_select_rr_stat = char(p.march_select_rr_stat);
if ~any(strcmp(p.march_select_rr_stat, {'median', 'mean'}))
    error('atrial_activity_12lead:march_rr_stat', ...
        'march_select_rr_stat: ''%s'' is not ''median'' or ''mean''', p.march_select_rr_stat);
end
% One view of the delineation: signals (uV), beats, the delineator's own points and the average beat.
v = detections_12lead_view(delineation, fs);
% The output with every field, as returned for a record that cannot be examined.
empty = struct('onset', zeros(1, 0), 'corr', zeros(1, 0), 'from_beat', false(1, 0));
out = struct();
out.examined = false;
out.p_waves = zeros(1, 0);
out.atrial_activity = [];
out.atrial_cycle_ms = NaN;
out.flutter_waves = [];
out.flutter_fib_indicator_count = NaN;
out.organized_atrial_activity = [];
out.atrial_activity_irregular = [];
out.consistent_p_morphology = [];
out.p_axis_varies = [];
out.P_waves = [];
out.edge_beat_p_unobserved = atrial12_edge_beat_p_unobserved(v, p.min_atrial_events);
out.events = empty;
out.candidates = empty;
out.beat_p = struct('beat', zeros(1, 0), 'onset', zeros(1, 0), 'peak', zeros(1, 0));
out.evidence = evidence_out(struct());
out.spectrum = struct('df_hz', NaN, 'oi', NaN, 'rel_power', NaN, 'lead', [], 'per_lead', struct());
out.march = [];
out.selection = [];
out.analysis = struct('leads', {{}}, 'rows', zeros(1, 0), 'residual', [], 'mask', [], 'peaks', [], 'info', [], ...
    'template', [], 'template_points', []);
out.params = p;
% Fewer than two beats: no QRS-T template and no RR interval; nothing is examined, every detection is missing.
if numel(v.beats) < 2
    return
end
% Stages 1-3: QRS-T cancellation, atrial peaks and spectrum; the candidate events (the beats' own P waves merged
% with the detected peaks).
a = atrial12_analysis(v, p);
merged = atrial12_merge_p(v, a, p);
% Stage 4: the type of atrial activity, judged on all candidates.
[activity, cycle, ev, a.march] = atrial12_classify(v, a, merged, p, pacing);
candidates = merged;
why = [];
% Stage 5: in discrete P activity, keep only the candidates that are P waves (drop ST-T residue).
if isequal(activity, 'discrete_p') && p.select_p
    [merged, why, candidates] = atrial12_select_p(v, a, merged, p);
end
% Stage 6: the detections. Every atrial wave that is not a beat's own P wave indicates flutter or fibrillation,
% except in discrete P activity where the extra waves are non-conducted P waves.
if ~isempty(activity)
    out.flutter_waves = strcmp(activity, 'flutter');
    out.organized_atrial_activity = strcmp(activity, 'discrete_p');
    if strcmp(activity, 'discrete_p')
        out.flutter_fib_indicator_count = 0.0;
    else
        out.flutter_fib_indicator_count = sum(~merged(:, 3));
    end
end
% Irregular atrial activity: fibrillation, or atrial waves at no constant or repeating rate.
if isequal(activity, 'fibrillation')
    out.atrial_activity_irregular = true;
elseif size(merged, 1) >= p.min_atrial_events
    out.atrial_activity_irregular = ~(ev.pp_constant || ev.repeating);
end
% One P morphology is judged only on enough events with a known correlation; flutter, fibrillation and no atrial
% activity have no consistent P wave by definition.
corr = merged(:, 2);
if isequal(activity, 'discrete_p') && numel(corr) >= p.discrete_min_p && all(isfinite(corr))
    out.consistent_p_morphology = ev.consistent;
elseif ischar(activity) && any(strcmp(activity, {'flutter', 'fibrillation', 'none'}))
    out.consistent_p_morphology = false;
end
out.examined = true;
out.p_waves = reshape(fix(merged(:, 1)), 1, []);
out.atrial_activity = activity;
if ischar(activity) && any(strcmp(activity, {'flutter', 'fibrillation'})) && ~isnan(cycle) && cycle ~= 0
    out.atrial_cycle_ms = round(cycle * k0.deci) / k0.deci;   % 0.1 ms, half away from zero
end
out.p_axis_varies = atrial12_p_axis_varies(v, activity, p);
out.P_waves = atrial12_p_class(v, activity, ev, p.p_class_min_uv, p.p_notch_params);
out.events = events_out(merged);
out.candidates = events_out(candidates);
out.beat_p = struct('beat', reshape(a.core_p(:, 1), 1, []), 'onset', reshape(round(a.core_p(:, 2)), 1, []), ...
    'peak', reshape(round(a.core_p(:, 3)), 1, []));
out.evidence = evidence_out(ev);
out.spectrum = a.spectrum;
out.march = a.march;
out.selection = why;
out.analysis = struct('leads', {v.leads(a.rows)}, 'rows', a.rows, 'residual', a.residual, 'mask', a.mask, ...
    'peaks', a.peaks, 'info', a.info, 'template', a.tpl, 'template_points', a.tp);
end

function e = events_out(items)
% events_out - The events struct (row fields onset, corr, from_beat) of n x 3 [onset, corr, from_beat] rows; the
% onsets are truncated to whole samples.
e = struct('onset', reshape(fix(items(:, 1)), 1, []), 'corr', reshape(double(items(:, 2)), 1, []), ...
    'from_beat', reshape(logical(items(:, 3)), 1, []));
end

function out = evidence_out(ev)
% evidence_out - The evidence of the classification with the fixed field set of the output: a missing number NaN, a missing flag
% [] (every field NaN or [] when the record was not classified)
k0 = atrial12_constants();
out = struct();
for i = 1 : numel(k0.evidence_keys)
    k = k0.evidence_keys{i};
    if any(strcmp(k, k0.evidence_numbers))
        if isfield(ev, k) && ~isempty(ev.(k))
            out.(k) = double(ev.(k));
        else
            out.(k) = NaN;
        end
    elseif isfield(ev, k)
        out.(k) = ev.(k);
    else
        out.(k) = [];
    end
end
end
