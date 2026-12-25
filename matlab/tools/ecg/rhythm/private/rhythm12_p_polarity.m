function [pol, how] = rhythm12_p_polarity(v, a, p)
% rhythm12_p_polarity - Net P area of the dominant P wave per lead (uV s) and its source, the polarity test of the sinus origin of rhythm_analysis_12lead.
%
%   With a time-locked P wave (P points on the average beat) the area is the
%   sum of the average beat's P wave from its onset level, in I, II and aVF
%   (source 'average beat'). Otherwise the P wave is not in the average beat,
%   and the area is that of the band-passed QRS-T cancellation residual
%   (the filtered output of atrial_peak_detect) averaged over
%   p_residual_window_ms (100 ms by default) from each detected P onset
%   (source 'residual'); averaging over the P waves attenuates the
%   ventricular residue, which is not time-locked to them. The residual
%   holds only the atrial leads, so lead I is derived by Einthoven's law as
%   II - III. An empty struct and [] with
%   fewer than min_p_events (3 by default) P waves or without lead II in the
%   residual. MATLAB port of rhythm_analysis_12lead._p_polarity.
%
% Syntax:
%   [pol, how] = rhythm12_p_polarity(v, a, p)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   a: The working atrial analysis (detections_12lead_atrial_state), or []
%   p: Struct of the options (min_p_events, p_residual_window_ms)
%
% Outputs:
%   pol: Struct of the net P areas (uV s), one field per lead measured
%   how: 'average beat', 'residual' or []
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: min_p_events and p_residual_window_ms are parameters (were module constants)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
gp = v.detection_points;
pol = struct();
how = [];
% Time-locked P wave: measured on the average beat, from its P onset level.
if is_point(gp, 'p_onset') && is_point(gp, 'p_offset')
    % P window clipped at the start of the average beat; 0-based, off exclusive.
    on = max(round(gp.p_onset - 1), 0);
    off = max(round(gp.p_offset - 1) + 1, 0);
    for lead = {'I', 'II', 'aVF'}
        k = find(strcmp(v.leads, lead{1}), 1);
        if ~isempty(k) && ~isempty(v.avg)
            x = v.avg(k, :);
            s = x(on + 1 : min(off, numel(x)));
            if numel(s) >= c.min_segment_samples
                pol.(lead{1}) = sum(s - s(1)) / v.fs;     % uV x samples to uV s
            end
        end
    end
    how = 'average beat';
    return
end
% P waves not locked to the QRS (AV block, dissociation): the mean residual over the detected P waves.
if isempty(a)
    return
end
merged = a.merged;
rows = v.leads(a.rows);
if size(merged, 1) < p.min_p_events || ~any(strcmp(rows, 'II'))
    return
end
y = a.info.filtered;
w = round(p.p_residual_window_ms / c.ms_per_s * v.fs);
segs = {};
for i = 1 : size(merged, 1)
    o = round(merged(i, 1));
    if o - 1 + w <= size(y, 2) && o >= 1        % the whole window inside the record
        segs{end + 1} = y(:, o : o + w - 1); %#ok<AGROW>
    end
end
if isempty(segs)
    return
end
m = mean(cat(3, segs{:}), 3);
% Net areas of the mean P wave per atrial lead; lead I from Einthoven's law (I = II - III).
area = struct();
for i = 1 : numel(rows)
    area.(rows{i}) = sum(m(i, :)) / v.fs;       % uV s
end
if isfield(area, 'II'), pol.II = area.II; end
if isfield(area, 'aVF'), pol.aVF = area.aVF; end
if isfield(area, 'II') && isfield(area, 'III')
    pol.I = area.II - area.III;
end
how = 'residual';
end

function tf = is_point(s, name)
% is_point - True when the point is a field of s and is not empty (a missing point is [])
tf = isstruct(s) && isfield(s, name) && ~isempty(s.(name));
end
