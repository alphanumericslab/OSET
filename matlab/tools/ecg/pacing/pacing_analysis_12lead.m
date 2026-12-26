function out = pacing_analysis_12lead(ecg, fs, delineation, lead_names, opts)
% pacing_analysis_12lead - Pacemaker analysis of a delineated 12-lead ECG: the pace spikes and their chambers, the paced beats, the spike count per lead, right-ventricular paced rhythm, enough unpaced beats, and spikes before the P waves and the QRS complexes.
%
%   The pace spikes are detected on the recorded ECG (pace_spike_detect on the
%   8 independent leads I, II, V1-V6, at least min_channels at once), assigned
%   to the beats of the delineation and to a chamber (pace_spike_classify),
%   and counted per lead (the spike's residual above amp_th_uv in that lead).
%
%   - RV_paced_rhythm: right-ventricular pacing gives 'a pattern similar to
%     that of LBBB' with 'a predominantly positive QRS in lead I and negative
%     QRS in leads III and V1' (Jennings et al. 2009, citing Ammann et al.
%     2005): at least rv_min_paced_share of the beats ventricular- or
%     AV-paced, the QRS at least rv_min_qrs_ms wide, the QRS of the average
%     beat negative in rv_negative_leads and positive in rv_positive_leads.
%     False without spikes; [] when spikes of unknown chamber could change the
%     answer or a polarity cannot be told.
%     Why lead III is not in the default rv_negative_leads ({'V1'}): the
%     criterion quoted above (positive I, negative III and V1) refers to
%     Ammann et al. 2005, whose algorithm reads leads V1 and I only and was
%     tested with the right-ventricular lead in the apex only. Apical pacing gives a
%     superior (left-deviated) frontal axis, hence a negative III; septal
%     pacing gives a less left-deviated axis (Mala et al. 2020), and with the
%     right-ventricular lead in the outflow tract the paced frontal axis is
%     often inferior (Barold et al. 2005), so lead III may be positive and a
%     negative-III rule would miss these right-ventricular sites. Lead V1 is
%     the lead that separates right-ventricular pacing (LBBB-like, negative
%     V1) from left-ventricular or biventricular pacing (RBBB-like, often
%     positive V1; Barold et al. 2005). For an apical-only rule add 'III':
%     rv_negative_leads={'V1','III'}.
%   - A spike inside the QRS of a beat (after its QRS onset + after_ms, not
%     after its delineated QRS offset) is attached to no beat: a stimulus in a
%     QRS did not start it (spike_in_qrs; the delineated QRS offsets are passed
%     to pace_spike_classify). Its chamber is 'unknown' by default,
%     'ventricular' with spike_in_qrs='ventricular' (pseudo-fusion: ventricular
%     timing without capture; the beat is not paced by it and the spike does
%     not count as an open question in the record flags).
%     spike_in_qrs='next_beat' is OSET 5.0.0: the QRS is taken to end after_ms
%     after the R peak, and a later spike in a wide QRS goes to the next beat
%     (often as 'atrial').
%   - enough_unpaced: at least min_unpaced_beats beats without a spike (a beat
%     without an attached spike may still own one of the spikes attached to no
%     beat; [] when that decides it).
%   - pace_spike_before_P / pace_spike_before_QRS: at least min_paced_share of
%     the dominant beats have an atrial / a ventricular or biventricular spike
%     ([] when spikes of unknown chamber could change the answer).
%
%   Method. A pacemaker stimulus (0.1-2 ms) is much narrower than any cardiac
%   wave and appears at the same instant in most leads. The stages are:
%   1. detection on the recorded ECG, before any filtering (the delineation
%      blanks the spikes before its filters): the residual of a sliding median
%      of median_ms exceeds amp_th_uv in at least min_channels of the 8
%      linearly independent leads I, II, V1-V6 at once (a derived limb lead
%      repeats the spike of I and II), and detections at most merge_ms apart are
%      one stimulus (pace_spike_detect);
%   2. the count per lead: the spikes whose residual in that lead, within one
%      sample of the spike, exceeds amp_th_uv;
%   3. assignment of every spike to the first beat whose QRS onset (or R peak)
%      follows it by at most max_lead_ms, and to a chamber from that interval:
%      a ventricular stimulus is followed at once by the QRS it captures
%      (within v_lead_ms), an atrial one precedes it by an AV delay, two
%      ventricular spikes within bv_ms are biventricular; the paced kind of
%      every beat follows from its spikes (pace_spike_classify);
%   4. the record detections from the paced kinds of the beats: RV-paced
%      rhythm, enough unpaced beats, spikes before the P wave and the QRS.
%   Spikes of unknown chamber or attached to no beat are carried as
%   uncertainty: a flag is [] when they could change it.
%
%   Detection limit: at 500 Hz a stimulus of 0.2-0.5 ms is seen only when the
%   recorder leaves a trace of it (see pace_spike_detect); an empty spike list
%   means 'none found in the samples', not 'no pacemaker'.
%
%   Thresholds that no cited source prints are chosen on PTB-XL 500 Hz
%   records; the biventricular limit bv_ms is Jennings et al.'s 'within
%   50ms'.
%
% Syntax:
%   out = pacing_analysis_12lead(ecg, fs, delineation)
%   out = pacing_analysis_12lead(ecg, fs, delineation, lead_names)
%   out = pacing_analysis_12lead(ecg, fs, delineation, lead_names, Name=Value)
%
% Inputs:
%   ecg: The recorded ECG given to ecg_delineate_12lead
%       (leads x samples, uV; samples x leads is accepted when its column
%       count, and not its row count, is the number of lead names, or of
%       delineated leads without lead_names),
%       with the pace spikes (the delineation removes them before filtering)
%   fs: Sampling frequency (Hz)
%   delineation: The output struct of ecg_delineate_12lead. A delineation
%       built by hand must hold the beats (r_peaks and the beats' points in
%       named_points): the average beats and their points are read only when
%       it has beats
%   lead_names: The lead names given with ecg (cell or string array); []
%       (default): ecg has one row per delineated lead, in the order of
%       delineation.leads
%   Name-Value options:
%   amp_th_uv: Spike threshold on the residual of the sliding median (uV; not
%       printed in the cited source). Default: 250
%   min_channels: Independent leads that must see a spike at once (count; not
%       printed in the cited source). Default: 3
%   median_ms: Length of the sliding median that removes a spike (ms).
%       Default: 10
%   merge_ms: Detections at most this far apart are one spike (ms). Default: 4
%   v_lead_ms, v_lead_r_ms, max_lead_ms, after_ms: Spike-to-beat limits of
%       pace_spike_classify (ms). Default: 50, 120, 400, 10
%   bv_ms: Ventricular spikes at most this far apart are biventricular (ms;
%       Jennings et al. 2009). Default: 50
%   rv_min_paced_share: Share of ventricular- or AV-paced beats of a
%       right-ventricular paced rhythm (unitless). Default: 0.5
%   rv_min_qrs_ms: Smallest QRS duration of a right-ventricular paced rhythm
%       (ms). Default: 120
%   rv_negative_leads, rv_positive_leads: Leads whose average-beat QRS must be
%       predominantly negative / positive (cell arrays). Default: {'V1'}, {'I'}
%       (III is left out on purpose; see RV_paced_rhythm above)
%   min_unpaced_beats: Fewest unpaced beats that are 'enough' (count).
%       Default: 3
%   min_paced_share: Share of the dominant beats with a spike before the P
%       wave / the QRS (unitless). Default: 0.5
%   spike_in_qrs: 'unknown' (default), 'ventricular' or 'next_beat': what a
%       spike inside the QRS of a beat is. 'unknown' and 'ventricular': the
%       per-beat QRS offsets of the delineation are given to
%       pace_spike_classify, the spike is attached to no beat (spike_beat NaN,
%       the beat's beat_paced unchanged) and its spike_chamber is 'unknown' or
%       'ventricular' (pseudo-fusion: ventricular timing without capture; a
%       ventricular spike of this kind is not counted among the spikes that
%       could still change a record flag). 'next_beat': no QRS offsets are
%       given (OSET 5.0.0): only a spike up to after_ms after the R peak is
%       inside the QRS, and a later one in a wide QRS is attached to the next
%       beat within max_lead_ms (often as 'atrial'). A beat without a
%       delineated QRS offset is handled as with 'next_beat'. Any other value
%       is an error (pacing_analysis_12lead:spike_in_qrs)
%
% Outputs:
%   out: Struct, always the same fields; [] for a missing flag or label, NaN
%       for a missing number:
%       examined: false when fewer than min_channels independent leads are
%           present (nothing else is supplied)
%       pace_spikes: 1 x spikes, the sample (1-based, record axis) of every
%           spike
%       spike_chamber: 1 x spikes cell array: 'atrial', 'ventricular',
%           'biventricular' or 'unknown'
%       spike_extent: 2 x spikes, the first and last sample (1-based) of every
%           spike
%       spike_beat: 1 x spikes, the beat (1-based) every spike belongs to, NaN
%           for none (also for a spike inside a QRS)
%       beat_paced: 1 x beats cell array (the R peaks of the delineation
%           when it has no delineated beats): [] (no spike), 'atrial',
%           'ventricular', 'av', 'biventricular' or 'unknown'
%       paced_class: 1 x beats cell array (as beat_paced): the paced beat class
%           ('atrial_paced', 'ventricular_paced', 'av_paced',
%           'biventricular_paced') or []
%       pace_spike_count: 1 x leads (of delineation.leads), the spikes seen in
%           that lead (NaN when not examined)
%       RV_paced_rhythm: true, false or []
%       enough_unpaced: true, false or []
%       pace_spike_before_P, pace_spike_before_QRS: true, false or []
%       pace_spike_associated_count: Spikes of a known chamber (NaN when not
%           examined)
%
%   Errors: the errors of detections_12lead_view (the recorded ECG does not
%   match the delineation).
%
% References:
%   J. A. A. Fairweather, P. Johnston, S. Luo, P. W. Macfarlane, Computer
%   analysis of implanted cardiac pacemaker rhythm, Computers in Cardiology
%   2007;34:193-196, doi:10.1109/CIC.2007.4745454.
%   M. Jennings, B. Devine, S. Luo, P. W. Macfarlane, Enhanced software based
%   detection of implanted cardiac pacemaker stimuli, Computers in Cardiology
%   2009;36:833-836.
%   P. Ammann, C. Sticherling, D. Kalusche, et al., An electrocardiogram-based
%   algorithm to detect loss of left ventricular capture during cardiac
%   resynchronization therapy, Ann Intern Med 2005;142:968-973.
%   doi:10.7326/0003-4819-142-12_part_1-200506210-00006 (leads V1 and I; RV
%   lead in the apex only).
%   S. S. Barold, B. Herweg, M. Giudici, Electrocardiographic follow-up of
%   biventricular pacemakers, Ann Noninvasive Electrocardiol 2005;10:231-255.
%   doi:10.1111/j.1542-474X.2005.10201.x (LV pacing: RBBB pattern in V1; RV
%   outflow-tract lead: inferior paced axis).
%   A. Mala, P. Osmancik, D. Herman, et al., Can QRS morphology be used to
%   differentiate between true septal vs. apparently septal lead placement?,
%   Eur Heart J Suppl 2020;22(Suppl F):F14-F22. doi:10.1093/eurheartj/suaa094
%   (apical pacing: more left-deviated axis than septal pacing).
%   K. Thygesen et al., Fourth universal definition of myocardial infarction
%   (2018), Circulation 2018;138:e618-e651. doi:10.1161/CIR.0000000000000617
%   (right ventricular paced rhythms).
%
% Revision History:
%   2026: First release in Python (ecg-diagnosis project); MATLAB port,
%       kept in sync with the Python version.
%   2026: Help explains why the default rv_negative_leads is {'V1'} without
%       III (pacing-site dependence of the frontal axis); no code change.
%   2026 (v5.1.0): spike_in_qrs ('unknown' default, 'ventricular',
%       'next_beat'): the delineated QRS offsets are passed to
%       pace_spike_classify, so a spike late in a wide QRS is attached to no
%       beat (5.0.0, 'next_beat': attached to the next beat, as an atrial
%       stimulus when that beat follows within max_lead_ms)
%
% Authors:
%   Reza Sameni, 2026: Python version and MATLAB port
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg
    fs (1,1) double
    delineation (1,1) struct
    lead_names = []
    opts.amp_th_uv (1,1) double = 250.0
    opts.min_channels (1,1) double = 3
    opts.median_ms (1,1) double = 10.0
    opts.merge_ms (1,1) double = 4.0
    opts.v_lead_ms (1,1) double = 50.0
    opts.v_lead_r_ms (1,1) double = 120.0
    opts.max_lead_ms (1,1) double = 400.0
    opts.after_ms (1,1) double = 10.0
    opts.bv_ms (1,1) double = 50.0
    opts.rv_min_paced_share (1,1) double = 0.5
    opts.rv_min_qrs_ms (1,1) double = 120.0
    opts.rv_negative_leads = {'V1'}
    opts.rv_positive_leads = {'I'}
    opts.min_unpaced_beats (1,1) double = 3
    opts.min_paced_share (1,1) double = 0.5
    opts.spike_in_qrs {mustBeTextScalar} = 'unknown'
end
spike_in_qrs = char(opts.spike_in_qrs);
if ~any(strcmp(spike_in_qrs, {'unknown', 'ventricular', 'next_beat'}))
    error('pacing_analysis_12lead:spike_in_qrs', ...
        'spike_in_qrs: ''%s'' is not ''unknown'', ''ventricular'' or ''next_beat''', spike_in_qrs);
end
% Samples around a spike (before, after) in which its residual is read per lead: at 500 Hz a stimulus shorter than
% a sample is smeared over one or two samples by the recorder's anti-alias filter (see pace_spike_detect). Given in
% samples on purpose: the anti-alias filter, and so the smear, scales with fs.
SPIKE_SPAN = [1, 1];
c = detections_12lead_constants();
amp_th_uv = opts.amp_th_uv;
min_channels = opts.min_channels;
% The view's rows are the delineated leads; the recorded ECG is mapped to them by lead name.
p = struct('rv_min_paced_share', opts.rv_min_paced_share, 'rv_min_qrs_ms', opts.rv_min_qrs_ms, ...
    'rv_negative_leads', {lead_list(opts.rv_negative_leads)}, 'rv_positive_leads', {lead_list(opts.rv_positive_leads)});
v = detections_12lead_view(delineation, fs, ecg, lead_names);
nl = numel(v.leads);
nb = numel(v.beats);
out = struct('examined', false, 'pace_spikes', zeros(1, 0), 'spike_chamber', {cell(1, 0)}, ...
    'spike_extent', zeros(2, 0), 'spike_beat', zeros(1, 0), 'beat_paced', {cell(1, nb)}, ...
    'paced_class', {cell(1, nb)}, 'pace_spike_count', nan(1, nl), 'RV_paced_rhythm', [], 'enough_unpaced', [], ...
    'pace_spike_before_P', [], 'pace_spike_before_QRS', [], 'pace_spike_associated_count', NaN);
% Spikes on the independent leads I, II, V1-V6 (fewer than min_channels of them: not examined).
ind = c.independent(ismember(c.independent, v.leads));
[~, rows] = ismember(ind, v.leads);
if numel(rows) < min_channels
    return
end
kw = {'amp_th', amp_th_uv, 'median_ms', opts.median_ms, 'merge_ms', opts.merge_ms};
[spikes, ~, extent] = pace_spike_detect(v.raw(rows, :), v.fs, 'min_channels', min_channels, kw{:});
% Residuals of all leads, to count the spikes per lead: only the residual of this call is used (min_channels = nl + 1
% is clipped to all nl leads inside pace_spike_detect; its detections are ignored).
[~, ~, ~, res_all] = pace_spike_detect(v.raw, v.fs, 'min_channels', nl + 1, kw{:});
% Spikes to beats and chambers (with the per-beat QRS onsets when the beats were delineated, else on the R peaks).
if nb
    r_peaks = [v.beats.r_peak];
    q = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats);
else
    r_peaks = v.r_peaks;
    q = [];
end
% The QRS offsets bound the QRS a spike may lie in (spike_in_qrs; 'next_beat': not given, as in OSET 5.0.0).
qoff = [];
if nb && ~strcmp(spike_in_qrs, 'next_beat')
    qoff = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_offset'), v.beats);
end
in_qrs_chamber = 'unknown';
if strcmp(spike_in_qrs, 'ventricular'), in_qrs_chamber = 'ventricular'; end
[chamber, beat_of, beat_paced] = pace_spike_classify(spikes, r_peaks, v.fs, 'qrs_onsets', q, ...
    'v_lead_ms', opts.v_lead_ms, 'v_lead_r_ms', opts.v_lead_r_ms, 'max_lead_ms', opts.max_lead_ms, ...
    'after_ms', opts.after_ms, 'bv_ms', opts.bv_ms, 'qrs_offsets', qoff, 'in_qrs_chamber', in_qrs_chamber);
beat_paced(cellfun(@isempty, beat_paced)) = {[]};     % no spike: [] (Python None)
% Spikes attached to no beat and of unknown chamber: they may still belong to a beat (a pseudo-fusion spike named
% ventricular is known not to have captured its beat, so it is not one of them).
n_unattached = sum(isnan(beat_of) & strcmp(chamber, 'unknown'));
% Spikes seen per lead: the largest residual magnitude within SPIKE_SPAN of the spike exceeds amp_th_uv.
n = size(res_all, 2);
counts = zeros(1, nl);
for li = 1 : nl
    a = abs(res_all(li, :));
    for s = spikes
        counts(li) = counts(li) + (max(a(max(s - SPIKE_SPAN(1), 1) : min(s + SPIKE_SPAN(2), n)), [], 'includenan') ...
            > amp_th_uv);
    end
end
% Paced beat class of every beat with a spike of known chamber.
classes = {'atrial', 'atrial_paced'; 'ventricular', 'ventricular_paced'; 'av', 'av_paced'; ...
    'biventricular', 'biventricular_paced'};
paced_class = cell(1, numel(beat_paced));
for i = 1 : numel(beat_paced)
    k = find(strcmp(classes(:, 1), beat_paced{i}), 1);
    if ~isempty(k), paced_class{i} = classes{k, 2}; end
end
out.examined = true;
out.pace_spikes = reshape(spikes, 1, []);
out.spike_chamber = reshape(chamber, 1, []);
out.spike_extent = reshape(extent, 2, []);
out.spike_beat = reshape(beat_of, 1, []);
out.beat_paced = reshape(beat_paced, 1, []);
out.paced_class = paced_class;
out.pace_spike_count = counts;
out.RV_paced_rhythm = rv_paced_rhythm(v, beat_paced, n_unattached, p);
out.pace_spike_associated_count = sum(~strcmp(chamber, 'unknown'));
% Record detections. Enough unpaced beats: a beat without an attached spike may still own one of the
% spikes attached to no beat, so true only when enough remain after giving each unattached spike to one of them,
% false when too few even before, else undecided ([]).
if isempty(spikes)
    out.enough_unpaced = true;
elseif nb
    unpaced = sum(cellfun(@isempty, beat_paced));
    if unpaced - n_unattached >= opts.min_unpaced_beats
        out.enough_unpaced = true;
    elseif unpaced < opts.min_unpaced_beats
        out.enough_unpaced = false;
    end
end
% Spikes before the P waves / the QRS complexes: false without spikes, else from the dominant beats ([] without
% delineated beats).
if isempty(spikes)
    out.pace_spike_before_P = false;
    out.pace_spike_before_QRS = false;
elseif nb
    out.pace_spike_before_P = share_flag(v.beats, beat_paced, chamber, beat_of, {'atrial'}, ...
        opts.min_paced_share, n_unattached);
    out.pace_spike_before_QRS = share_flag(v.beats, beat_paced, chamber, beat_of, {'ventricular', 'biventricular'}, ...
        opts.min_paced_share, n_unattached);
end
end

function c = lead_list(x)
% lead_list - Lead names (char, cell or string array) as a 1 x n cell array of char.
c = reshape(cellstr(string(x)), 1, []);
end

function pol = qrs_polarity(v, lead)
% qrs_polarity - +1 / -1 when the average beat's QRS of the lead is predominantly positive / negative (the larger of the
% largest positive and negative deflections from the QRS-onset level), [] when it cannot be told.
% The lead's own QRS onset and end are used when the average beat has them, else the global ones; [] without
% the lead's average beat, without QRS points or with fewer than two QRS samples.
pol = [];
k = find(strcmp(v.leads, lead), 1);
if isempty(v.avg) || isempty(k)
    return
end
pts = v.avg_points{k};
on = lead_or_global(pts, v.detection_points, 'qrs_onset');
off = lead_or_global(pts, v.detection_points, 'qrs_offset');
if isempty(on) || isempty(off) || off <= on
    return
end
beat = double(v.avg(k, :));
seg = beat(max(round(on), 1) : min(round(off), numel(beat)));
if numel(seg) < 2
    return
end
seg = seg - seg(1);
if max(seg) >= -min(seg)
    pol = 1;
else
    pol = -1;
end
end

function x = lead_or_global(pts, g, name)
% lead_or_global - The lead's point when its point struct has the field (even [] for absent), else the global
% one ([] when neither has it).
if isstruct(pts) && isfield(pts, name)
    x = pts.(name);
elseif isstruct(g) && isfield(g, name)
    x = g.(name);
else
    x = [];
end
end

function ms = qrs_ms(v)
% qrs_ms - QRS duration (ms) of the average beat: from the global QRS onset and end, else from the earliest lead onset
% to the latest lead end (the multilead QRS); [] without QRS points.
g = v.detection_points;
[g_on, has_on] = present(g, 'qrs_onset');
[g_off, has_off] = present(g, 'qrs_offset');
if has_on && has_off
    ms = v.ms(g_off - g_on);
    return
end
ons = []; offs = [];
for i = 1 : numel(v.avg_points)
    [x, h] = present(v.avg_points{i}, 'qrs_onset');
    if h, ons(end + 1) = x; end %#ok<AGROW>
    [x, h] = present(v.avg_points{i}, 'qrs_offset');
    if h, offs(end + 1) = x; end %#ok<AGROW>
end
if ~isempty(ons) && ~isempty(offs)
    ms = v.ms(max(offs) - min(ons));
else
    ms = [];
end
end

function [x, has] = present(s, name)
% present - The value of a field that is there and not [] (Python: not None), as double; NaN and has = false
% otherwise.
has = isstruct(s) && isfield(s, name) && ~isempty(s.(name));
if has, x = double(s.(name)); else, x = NaN; end
end

function r = rv_paced_rhythm(v, beat_paced, n_unattached, p)
% rv_paced_rhythm - Right-ventricular paced rhythm: an LBBB-like wide QRS, negative in V1 and positive in I (Jennings et al. 2009),
% in a rhythm whose beats are mostly ventricular- or AV-paced.
% n_unattached spikes (attached to no beat, of unknown chamber) may still be ventricular stimuli, so they count
% with the unknown-chamber beats toward the paced share. True / false, or [] when the unknown spikes could
% change the answer, there are no beats, or the QRS width or a polarity cannot be measured. False without spikes.
if all(cellfun(@isempty, beat_paced)) && n_unattached == 0
    r = false;
    return
end
n = numel(beat_paced);
r = [];
if n == 0
    return
end
% The share of ventricular- or AV-paced beats; below the limit, the answer stays open ([]) when the beats with
% unknown-chamber spikes and the unattached spikes could still reach it.
vent = sum(strcmp(beat_paced, 'ventricular') | strcmp(beat_paced, 'av')) / n;
if vent < p.rv_min_paced_share
    unknown = (sum(strcmp(beat_paced, 'unknown')) + n_unattached) / n;
    if vent + unknown >= p.rv_min_paced_share
        r = [];
    else
        r = false;
    end
    return
end
% The LBBB-like morphology of the average beat
qrs = qrs_ms(v);
neg = cellfun(@(lead) qrs_polarity(v, lead), p.rv_negative_leads, 'UniformOutput', false);
pos = cellfun(@(lead) qrs_polarity(v, lead), p.rv_positive_leads, 'UniformOutput', false);
if isempty(qrs) || any(cellfun(@isempty, [neg, pos]))
    return
end
r = qrs >= p.rv_min_qrs_ms && all([neg{:}] < 0) && all([pos{:}] > 0);
end

function f = share_flag(beats, beat_paced, chamber, beat_of, kinds, th, n_unattached)
% share_flag - True when at least th of the dominant beats have a spike of the given chambers; [] when spikes of unknown
% chamber (in a beat, or attached to none) could change the answer, or without dominant beats.
% Only the dominant (normal-cluster) beats count, so that ectopic or fused beats do not decide whether the rhythm
% is paced in that chamber. The unknown spikes are counted as if all of the asked chamber: if even then the share
% stays below th the answer is false.
idx = find([beats.normal]);
f = [];
if isempty(idx)
    return
end
has = 0;
for i = idx
    has = has + any(ismember(chamber(beat_of == i), kinds));
end
has = has / numel(idx);
unk = (sum(strcmp(beat_paced(idx), 'unknown')) + n_unattached) / numel(idx);
if has >= th
    f = true;
elseif has + unk >= th
    f = [];
else
    f = false;
end
end
