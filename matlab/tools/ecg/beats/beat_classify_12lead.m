function out = beat_classify_12lead(ecg, fs, delineation, lead_names, opts)
% beat_classify_12lead - Class of every beat of a delineated 12-lead ECG and whether it is usable for measurement.
%
%   Each beat is classed as dominant, premature atrial / junctional /
%   ventricular, ventricular interpolated, fusion, aberrant, junctional /
%   ventricular escape, paced (atrial, ventricular, AV, biventricular) or
%   unclassified, and flagged usable when noise does not make it unfit for
%   measurement.
%
%   Method. The classes follow the rhythm classifier beat_class_rhythm, which
%   judges every beat by its QRS shape cluster (the delineation's dominant
%   cluster 1 against the others), its QRS width (wide from wide_qrs_ms, or
%   the dominant QRS + wide_delta_ms), its timing (the RR ratio against the
%   local RR of the dominant beats: premature below premature_ratio, late
%   above escape_ratio) and the P wave before it (a PR within pr_range_ms;
%   the sinus P wave when it correlates with the P template at least
%   p_corr_min). The stages are:
%   1. Per-beat inputs (beat12_inputs): the QRS points of the delineation (a
%      beat without a delineated QRS onset gets its cluster's median
%      onset-to-R distance) and, from atrial_activity_12lead, the P wave that
%      may conduct each beat (the latest P onset after the previous QRS
%      onset and before the beat's QRS onset), its correlation with the P
%      template of the average beat and whether it is a distinct premature P
%      wave (after the previous T end and early on the atrial cycle).
%   2. The paced kind of every beat from pacing_analysis_12lead, which wins
%      over the other rules (spikes of unknown chamber do not make a beat
%      paced).
%   3. Classification. With atrial fibrillation or flutter, the P-wave and
%      prematurity rules of supraventricular beats do not apply (the
%      classifier's atrial input).
%   4. A second look for the P wave of every narrow premature beat classed
%      junctional (beat12_premature_p, premature_p_search). The P wave of a
%      premature atrial beat is 'premature, abnormal', often small or on the
%      preceding T wave, below the record-wide threshold of the atrial peaks,
%      so the beat first reads junctional. The search runs from the longest
%      PR of pr_range_ms before the QRS onset (not before the preceding QRS
%      offset + premature_p_guard_ms) to the QRS onset; a P wave found there,
%      at least the shortest PR before the QRS, gives the beat its PR and its
%      template correlation, and the classes are computed again.
%   5. The usable flag (beat12_usable): false when the beat's QRS correlates
%      with its cluster template below usable_min_corr (a QRS distorted by
%      noise), or when its 1-s window has artifact (more than strokes_per_s
%      strokes of stroke_uv, as in sqi_ecg_12lead) in at least
%      usable_artifact_share of the present independent leads (I, II,
%      V1-V6; the share is not from the cited sources).
%
% Syntax:
%   out = beat_classify_12lead(ecg, fs, delineation)
%   out = beat_classify_12lead(ecg, fs, delineation, lead_names)
%   out = beat_classify_12lead(ecg, fs, delineation, lead_names, Name=Value)
%
% Inputs:
%   ecg: The recorded ECG given to ecg_delineate_12lead
%       (leads x samples, uV; samples x leads is accepted when its column
%       count, and not its row count, is the number of lead names, or of
%       delineated leads without lead_names),
%       for the artifact test
%   fs: Sampling frequency (Hz)
%   delineation: The output struct of ecg_delineate_12lead
%   lead_names: The lead names given with ecg (cell or string array); []
%       (default): ecg has one row per delineated lead, in the order of
%       delineation.leads
%   Name-Value options:
%   atrial: The output struct of atrial_activity_12lead (the P waves and the
%       type of atrial activity); [] (default): no P wave is known and the
%       activity is taken as discrete P waves
%   pacing: The output struct of pacing_analysis_12lead (paced beats; spikes
%       removed before the artifact test). Default: []
%   quality: The output struct of sqi_ecg_12lead (the present leads of the
%       artifact test; when it marks no lead present, no beat is usable; when
%       it marks leads present but no independent one, the share is taken
%       over the present leads, derived ones included). Default: [] (every
%       lead counts as present)
%   premature_ratio, escape_ratio: RR-ratio limits of a premature and a late
%       beat (unitless; the premature limit is empirical, no record; the late
%       limit as MEANS '> 1.2'). Default: 0.9, 1.2
%   p_premature_ratio: PP-ratio limit of a premature P wave (unitless): a P
%       wave is a distinct premature P wave (p_clear) when its PP interval
%       is below p_premature_ratio times the sinus PP. Default: [] (the
%       value of premature_ratio)
%   pr_range_ms: PR range of a P wave that may conduct the QRS (ms; normal PR
%       120-200, a profound first-degree block 400, the lower limit admits
%       short-PR conduction). Default: [80, 400]
%   p_corr_min: Correlation from which the P wave is the sinus P wave
%       (unitless). Default: 0.8
%   wide_qrs_ms, wide_delta_ms: Wide QRS: at least wide_qrs_ms, or the
%       dominant QRS + wide_delta_ms (ms). Default: 120, 20
%   pr_tol_ms: PR tolerance of a conducted premature P wave (ms). Default: 20
%   interp_sum_ratio: Largest (RR before + RR after) / reference RR of an
%       interpolated beat (unitless). Default: 1.3
%   fusion_pr_ms: PR shortening of a fusion beat (ms). Default: 40
%   pac_marked_ratio: RR ratio below which a premature beat with a sinus-like
%       P wave is atrial premature (unitless; [] (default): off)
%   pac_pr_delta_ms: A premature beat whose PR differs from the dominant PR by
%       more than this is atrial premature (ms; []: off). Default: 60
%   premature_p_search: The second look for the P wave of a premature beat.
%       Default: true
%   premature_p_guard_ms: The second look starts at least this after the
%       preceding QRS offset (ms). Default: 40
%   usable_min_corr: Smallest correlation of a usable beat with its cluster
%       template (unitless). Default: 0.5
%   usable_artifact_share: Share of the present independent leads (the
%       present leads when none of them is present) with artifact in the
%       beat's 1-s window from which it is not usable (unitless). Default: 0.5
%   stroke_uv, strokes_per_s, stroke_counts_as, mains_hz, mains_q: The
%       artifact test, as sqi_ecg_12lead (uV, count, 'cycle' or 'excursion',
%       Hz, unitless). Default: 100, 16, 'cycle', [50, 60], 30
%   p_corr_lag_ms: Best-lag range of the correlation of a premature beat's P
%       wave (the second look) with the P template (ms), as p_corr_lag_ms of
%       atrial_activity_12lead. Default: 20
%   compensatory_pause_tol: Tolerance (unitless) of the compensatory pause
%       that exempts the beat after a premature beat from the escape test:
%       exempt when RR(i-1) + RR(i) <= 2 x reference RR x this
%       (compensatory_pause_tol of beat_class_rhythm, where the default is
%       justified; Inf: exempt whatever the pause; 0: never). Default: 1.2
%
% Outputs:
%   out: Struct, always the same fields (per-beat rows over the beats of the
%       delineation):
%       beat_class: 1 x beats cell array of 'dominant', 'atrial_premature',
%           'junctional_premature', 'ventricular_premature',
%           'ventricular_interpolated', 'fusion', 'aberrant',
%           'junctional_escape', 'ventricular_escape', 'atrial_paced',
%           'ventricular_paced', 'av_paced', 'biventricular_paced' or
%           'unclassified'. An incomplete beat of the delineation
%           (beat_labels 0, listed in its incomplete_beats: a beat the record
%           does not wholly contain) is 'unclassified': its shape was not
%           judged. It still counts as a beat in the RR intervals of its
%           neighbors
%       usable: 1 x beats logical; an incomplete beat is not usable
%       qrs_onset, qrs_offset: 1 x beats, the QRS points used (1-based samples,
%           record axis; a missing onset filled from the cluster; NaN missing)
%       qrs_ms, pr_ms: 1 x beats QRS duration and PR interval (ms; NaN
%           missing)
%       p_corr: 1 x beats correlation of the beat's P wave with the P template
%           (NaN unknown)
%       p_clear: 1 x beats logical, the beat's P wave is a distinct premature P
%           wave
%       premature_p_found: 1 x k beats (1-based) whose P wave the second look
%           found
%       info: The details of beat_class_rhythm (dominant_qrs_ms, rr_ratio,
%           has_p, ...)
%
% Notes:
%   - With a quality that marks no lead present, no beat is usable (nothing
%     was recorded to measure). With leads present but no independent one
%     (e.g. only aVR, aVL, aVF), the artifact share is taken over the present
%     leads, derived ones included, so that the artifact test stays on
%     recorded leads.
%   - Errors: detections_12lead_artifact_windows:stroke_counts_as (another
%     stroke_counts_as); the errors of detections_12lead_view (the recorded
%     ECG does not match the delineation).
%
% Example:
%   % Beat classes of a delineated 12-lead ECG (12 x N, uV, sampled at fs)
%   d = ecg_delineate_12lead(ecg, fs, lead_names);
%   at = atrial_activity_12lead(d, fs);
%   out = beat_classify_12lead(ecg, fs, d, lead_names, atrial=at);
%   pvc = find(strcmp(out.beat_class, 'ventricular_premature'));
%
% References:
%   - Welch Allyn. MEANS ECG Physicians' Manual for Welch Allyn CP Series
%     Electrocardiographs, DIR 80011564 Ver F, 2016: RR ratio limit 1.2 of
%     escape beats.
%   - Philips. DXL ECG Algorithm Physician's Guide, 453564106411 Rev J,
%     2025: premature and interpolated complexes; the AFACT artifact
%     criterion.
%   - Fatemi, M. An Overview of Electrocardiography: Devices, Features and
%     Diagnosis, technical report (the Emory report), May 2016, unpublished:
%     normal PR 120-200 ms; 'a premature, abnormal P wave'.
%   - Drezner, J. A., et al. (2017). International criteria for
%     electrocardiographic interpretation in athletes: consensus statement.
%     British Journal of Sports Medicine, 51, 704-731.
%     doi:10.1136/bjsports-2016-097331 (a profound first-degree block
%     reaches 400 ms).
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port
%   2026: A quality that marks no lead present makes every beat unusable
%       (every lead was counted as present); with leads present but
%       no independent one, the artifact share is taken over the present
%       leads
%   2026: p_corr_lag_ms exposed as a parameter (was a module constant),
%       default unchanged; the premature RR ratio 0.9 is empirical, its
%       vendor citation removed
%   2026: p_premature_ratio, the PP-ratio limit of a premature P wave (was
%       premature_ratio, the RR-ratio limit of premature QRS complexes);
%       default premature_ratio, results unchanged
%   2026 (v5.1.0): An incomplete beat of the delineation (beat_labels 0: a
%       beat the record does not wholly contain) is 'unclassified' and not
%       usable; compensatory_pause_tol (default 1.2) passed to
%       beat_class_rhythm: the beat after a premature beat is exempt from the
%       escape test only when its pause is compensatory or shorter (5.0.0: Inf
%       for the dominant shape, 0 for a narrow other shape)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg
    fs (1,1) double
    delineation (1,1) struct
    lead_names = []
    opts.atrial = []
    opts.pacing = []
    opts.quality = []
    opts.premature_ratio (1,1) double = 0.9
    opts.escape_ratio (1,1) double = 1.2
    opts.p_premature_ratio double {mustBeScalarOrEmpty} = []
    opts.pr_range_ms (1,2) double = [80.0, 400.0]
    opts.p_corr_min (1,1) double = 0.8
    opts.wide_qrs_ms (1,1) double = 120.0
    opts.wide_delta_ms (1,1) double = 20.0
    opts.pr_tol_ms (1,1) double = 20.0
    opts.interp_sum_ratio (1,1) double = 1.3
    opts.fusion_pr_ms (1,1) double = 40.0
    opts.pac_marked_ratio = []
    opts.pac_pr_delta_ms = 60.0
    opts.premature_p_search (1,1) logical = true
    opts.premature_p_guard_ms (1,1) double = 40.0
    opts.usable_min_corr (1,1) double = 0.5
    opts.usable_artifact_share (1,1) double = 0.5
    opts.stroke_uv (1,1) double = 100.0
    opts.strokes_per_s (1,1) double = 16
    opts.stroke_counts_as {mustBeTextScalar} = 'cycle'
    opts.mains_hz double = [50.0, 60.0]
    opts.mains_q (1,1) double = 30.0
    opts.p_corr_lag_ms (1,1) double = 20.0
    opts.compensatory_pause_tol (1,1) double = 1.2
end
if isempty(opts.p_premature_ratio)
    opts.p_premature_ratio = opts.premature_ratio; % one prematurity limit for P waves and QRS complexes
end
p = struct('premature_ratio', opts.premature_ratio, 'p_premature_ratio', opts.p_premature_ratio, ...
    'pr_range_ms', opts.pr_range_ms, ...
    'premature_p_search', opts.premature_p_search, 'premature_p_guard_ms', opts.premature_p_guard_ms, ...
    'usable_min_corr', opts.usable_min_corr, 'usable_artifact_share', opts.usable_artifact_share, ...
    'stroke_uv', opts.stroke_uv, 'strokes_per_s', opts.strokes_per_s, ...
    'stroke_counts_as', char(opts.stroke_counts_as), 'mains_hz', opts.mains_hz, 'mains_q', opts.mains_q, ...
    'p_corr_lag_ms', opts.p_corr_lag_ms);
c = detections_12lead_constants();
v = detections_12lead_view(delineation, fs, ecg, lead_names);
nb = numel(v.beats);
% No beats: the empty result, with the classifier's details and their fixed fields
if nb == 0
    [~, info] = beat_class_rhythm(zeros(1, 0), v.fs, false(1, 0), 'qrs_ms', zeros(1, 0), 'pr_ms', zeros(1, 0), ...
        'p_corr', zeros(1, 0), 'paced', [], 'atrial', 'discrete_p', 'p_clear', false(1, 0));
    out = struct('beat_class', {cell(1, 0)}, 'usable', false(1, 0), 'qrs_onset', zeros(1, 0), ...
        'qrs_offset', zeros(1, 0), 'qrs_ms', zeros(1, 0), 'pr_ms', zeros(1, 0), 'p_corr', zeros(1, 0), ...
        'p_clear', false(1, 0), 'premature_p_found', zeros(1, 0), 'info', info);
    return
end
% Per-beat inputs and paced kinds (spikes of unknown chamber do not make a beat paced)
a = detections_12lead_atrial_state(opts.atrial);
bi = beat12_inputs(v, a, p);
paced = [];
pacing = opts.pacing;
if ~isempty(pacing) && isstruct(pacing) && isfield(pacing, 'examined') && isequal(pacing.examined, true) && ...
        isfield(pacing, 'beat_paced') && numel(pacing.beat_paced) == nb
    bp = pacing.beat_paced;
    if ~iscell(bp), bp = cellstr(bp); end
    paced = cell(1, nb);
    for i = 1 : nb
        if ischar(bp{i}) && any(strcmp(c.paced_kinds, bp{i}))
            paced{i} = bp{i};
        end
    end
end
% Classification; without an atrial analysis the activity is taken as discrete P waves
dominant = logical([v.beats.normal]);
activity = 'discrete_p';
if ~isempty(bi.atrial)
    activity = bi.atrial;
end
kw = {'premature_ratio', opts.premature_ratio, 'escape_ratio', opts.escape_ratio, ...
    'pr_range_ms', opts.pr_range_ms, 'p_corr_min', opts.p_corr_min, 'wide_qrs_ms', opts.wide_qrs_ms, ...
    'wide_delta_ms', opts.wide_delta_ms, 'pr_tol_ms', opts.pr_tol_ms, 'interp_sum_ratio', opts.interp_sum_ratio, ...
    'fusion_pr_ms', opts.fusion_pr_ms, 'pac_marked_ratio', opts.pac_marked_ratio, ...
    'pac_pr_delta_ms', opts.pac_pr_delta_ms, 'compensatory_pause_tol', opts.compensatory_pause_tol};
% An incomplete beat (no shape cluster: the record does not wholly contain it) is unclassified
incomplete = false(1, nb);
if numel(v.labels) == nb
    incomplete = reshape(v.labels < 1, 1, []);
end
[cls, info] = beat_class_rhythm(bi.r, v.fs, dominant, 'qrs_ms', bi.qrs_ms, 'pr_ms', bi.pr_ms, ...
    'p_corr', bi.p_corr, 'paced', paced, 'atrial', activity, 'p_clear', bi.p_clear, kw{:});
cls(incomplete) = {'unclassified'};
% Second look for the P waves of premature beats classed junctional; classify again when one is found
[bi, found] = beat12_premature_p(v, a, bi, cls, p);
if ~isempty(found)
    [cls, info] = beat_class_rhythm(bi.r, v.fs, dominant, 'qrs_ms', bi.qrs_ms, 'pr_ms', bi.pr_ms, ...
        'p_corr', bi.p_corr, 'paced', paced, 'atrial', activity, 'p_clear', bi.p_clear, kw{:});
    cls(incomplete) = {'unclassified'};
end
% Usable flag: cluster correlation and artifact in the 1-s window of each beat; an incomplete beat is not usable
usable = beat12_usable(v, pacing, opts.quality, p);
usable(incomplete) = false;
out = struct('beat_class', {reshape(cls, 1, [])}, 'usable', usable, ...
    'qrs_onset', bi.qrs_onset, 'qrs_offset', bi.qrs_offset, 'qrs_ms', bi.qrs_ms, 'pr_ms', bi.pr_ms, ...
    'p_corr', bi.p_corr, 'p_clear', logical(bi.p_clear), 'premature_p_found', found, 'info', info);
end
