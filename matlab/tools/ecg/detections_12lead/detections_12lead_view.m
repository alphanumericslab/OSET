function v = detections_12lead_view(delineation, fs, ecg, lead_names)
% detections_12lead_view - One record's 12-lead delineation as a flat view (leads, signals, beats, points) for the detectors.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.DelineationView); not part of the public API.
%
%   The result of ecg_delineate_12lead seen as one record: leads, signals,
%   beats with their points, average beats with their points and the
%   delineator's own global points. Two signals are kept:
%   - the filtered ECG of the delineation (baseline wander and mains removed,
%     pace spikes blanked), on which the waves are measured;
%   - the recorded ECG (only the unit converted; optional), on which the pace
%     spikes and the signal quality are measured, since the delineation
%     blanks the pace spikes before its filters.
%
%   The detectors read the points in the delineator's naming (named_points of
%   the delineation: p_onset ... t_offset, u_onset ...), where a point known
%   to be absent is [] and a point not delineated is a field left out. The
%   global points they read are the delineator's own (named_points.own,
%   before the Bayesian fusion), for two reasons: the fused points are
%   calibrated to a reference's interval measurements (12SL by default) and
%   lose non-conducted P waves, and the detectors were tuned on the
%   delineator's own points (the P-wave template, the QRS and ST-T windows).
%
%   Without beat points (a failed delineation: named_points empty) the view has
%   no beats, no average beats and no average-beat points, so every detector
%   returns its not-examined result.
%
% Syntax:
%   v = detections_12lead_view(delineation, fs)
%   v = detections_12lead_view(delineation, fs, ecg)
%   v = detections_12lead_view(delineation, fs, ecg, lead_names)
%
% Inputs:
%   delineation: The output struct of ecg_delineate_12lead (1-based indexes).
%       named_points.leads and named_points.beats may be cell arrays or struct
%       arrays of point structs; info.beat_p_corr a vector (NaN where unknown)
%       or a cell array ([] where unknown)
%   fs: Sampling frequency (Hz)
%   ecg: The recorded ECG given to ecg_delineate_12lead (leads x samples, uV),
%       mapped to the delineated leads by detections_12lead_raw_rows; [] (the
%       default) for none
%   lead_names: The lead names given with ecg ([], the default: ecg has one
%       row per delineated lead, in the delineation's order)
%
% Outputs:
%   v: Struct (the attributes of DelineationView):
%       fs: Sampling frequency (Hz, double)
%       leads: 1 x L cell array of the delineated leads
%       signals: L x samples, the filtered ECG (uV)
%       raw: L x samples, the recorded ECG (uV), or [] without ecg
%       r_peaks: 1 x beats R peaks (1-based samples)
%       beats: 1 x nb struct array, fields r_peak (1-based sample), normal
%           (logical, a dominant beat) and points (struct of the beat's points,
%           delineator naming); 1 x 0 without beat points
%       avg: L x samples, the average beat of every lead (row i: lead i), or []
%           without beat points
%       avg_points: 1 x L cell array of the point structs of the average beat
%           of every lead, or {} without beat points
%       global_points: Struct, the fused global points (named_points.global_points)
%       detection_points: Struct, the delineator's own global points
%           (named_points.own; the fused ones when no fusion ran)
%       labels: 1 x beats QRS-shape cluster of every beat (1-based, as the
%           delineation's beat_labels: 1 is the dominant shape; Python: 0-based)
%       lags: 1 x beats template lag of every beat (samples)
%       cluster_corr: 1 x beats correlation with the cluster's template
%       p_sync: The P-wave synchrony of the record (NaN when unknown)
%       beat_p_corr: 1 x n P-match correlation of every beat (NaN without a P
%           match)
%       lead: Function handle, v.lead(name) is the filtered signal (1 x
%           samples) of a lead (error detections_12lead_view:lead for a lead
%           not delineated)
%       ms: Function handle, v.ms(n) is n samples in ms
%
%   Errors: detections_12lead_view:input, when the recorded ECG does not match
%   the delineation's signals; the errors of detections_12lead_raw_rows.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3
    ecg = [];
end
if nargin < 4
    lead_names = [];
end
d = delineation;
c = detections_12lead_constants();
% Signals: the filtered ECG of the delineation and, when given, the recorded ECG mapped to the same leads.
v = struct();
v.fs = double(fs);
v.leads = reshape(cellstr(string(d.leads)), 1, []);
v.signals = double(d.ecg_filtered);
if isempty(ecg)
    v.raw = [];
else
    v.raw = detections_12lead_raw_rows(ecg, v.leads, lead_names);
end
if ~isempty(v.raw) && ~isequal(size(v.raw), size(v.signals))
    error('detections_12lead_view:input', 'ecg rows (%d, %d) do not match the delineation''s signals (%d, %d)', ...
        size(v.raw, 1), size(v.raw, 2), size(v.signals, 1), size(v.signals, 2));
end
v.r_peaks = row(d.r_peaks);
% Beats and their points (none when the delineation failed and named_points is empty).
named = struct();
if isfield(d, 'named_points') && isstruct(d.named_points) && ~isempty(d.named_points)
    named = d.named_points;
end
info = struct();
if isfield(d, 'info') && isstruct(d.info) && ~isempty(d.info)
    info = d.info;
end
if isempty(fieldnames(named))
    nb = 0;
else
    nb = numel(v.r_peaks);
end
dom = logical(row(d.dominant));
beat_pts = as_cell(get_field(named, 'beats', {}));
v.beats = struct('r_peak', cell(1, nb), 'normal', cell(1, nb), 'points', cell(1, nb));
for i = 1 : nb
    v.beats(i).r_peak = v.r_peaks(i);
    v.beats(i).normal = dom(i);
    v.beats(i).points = beat_pts{i};
end
% Average beats and their per-lead points (an empty point struct per lead when none are given).
nl = numel(v.leads);
if nb
    v.avg = double(d.avg_beat);
    lp = as_cell(get_field(named, 'leads', {}));
    if isempty(lp)
        lp = repmat({struct()}, 1, nl);
    end
    v.avg_points = reshape(lp(1 : nl), 1, []);
else
    v.avg = [];
    v.avg_points = {};
end
% Global points: the fused ones, and the delineator's own ones that the detectors read (the fused ones when no
% fusion ran).
v.global_points = get_field(named, 'global_points', struct());
v.detection_points = get_field(named, 'own', struct());
if ~isstruct(v.detection_points) || isempty(fieldnames(v.detection_points))
    v.detection_points = v.global_points;
end
% Per-beat shape clusters, alignment lags and template correlations; the P-wave synchrony of the record.
v.labels = row(d.beat_labels);
v.lags = row(d.beat_lags);
v.cluster_corr = row(d.cluster_corr);
v.p_sync = detections_12lead_number(get_field(info, 'p_sync', []));
bpc = get_field(info, 'beat_p_corr', []);
if iscell(bpc)                                   % [] where a beat has no P match
    bpc = cellfun(@detections_12lead_number, bpc);
end
v.beat_p_corr = row(bpc);
% Accessors: a lead's filtered signal and samples-to-ms (fs captured by value in the handle).
v.lead = @(name) lead_signal(v.signals, v.leads, name);
fs_ = v.fs;
v.ms = @(n_samples) c.ms_per_s * n_samples / fs_;
end

function x = lead_signal(signals, leads, name)
% lead_signal - The filtered signal of a lead (the row of signals named name);
% an error for a lead that was not delineated.
k = find(strcmp(leads, name), 1);
if isempty(k)
    error('detections_12lead_view:lead', '''%s'' is not a delineated lead', name);
end
x = signals(k, :);
end

function x = row(x)
% row - The values as a double row.
x = reshape(double(x), 1, []);
end

function v = get_field(s, name, default)
% get_field - s.(name), or default when s is not a scalar struct with that
% field (Python's dict.get).
if isstruct(s) && isscalar(s) && isfield(s, name)
    v = s.(name);
else
    v = default;
end
end

function c = as_cell(x)
% as_cell - A cell array (1 x n) of the point structs of a struct array or
% cell array ({} for anything else), so both forms of named_points are read
% alike.
if iscell(x)
    c = reshape(x, 1, []);
elseif isstruct(x)
    c = reshape(num2cell(x), 1, []);
else
    c = {};
end
end
