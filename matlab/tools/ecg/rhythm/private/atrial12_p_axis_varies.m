function tf = atrial12_p_axis_varies(v, activity, p)
% atrial12_p_axis_varies - Whether the frontal P axis of a delineated 12-lead ECG varies from beat to beat (atrial_activity_12lead).
%
%   The frontal axis of the P wave of every beat with one (net area from its P onset level over its P onset to
%   offset, in I and aVF; axis atan2(aVF, I)) ranges, between the
%   percentiles p_axis_percentiles (%; 10 and 90 by default), over more than
%   p_axis_vary_deg degrees: the P waves come from more than one atrial focus
%   (Philips WPACE 'varying PR interval & P axis'). The percentiles make the
%   range robust to one badly delineated beat. MATLAB port of
%   atrial_activity_12lead._p_axis_varies.
%
% Syntax:
%   tf = atrial12_p_axis_varies(v, activity, p)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   activity: The type of atrial activity (char or [])
%   p: The parameters of atrial_activity_12lead (p_axis_vary_deg,
%       p_axis_percentiles, min_atrial_events)
%
% Outputs:
%   tf: True or false; [] without leads I and aVF or with fewer than
%       min_atrial_events such beats; false in fibrillation, flutter or without atrial activity
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The percentiles, the threshold and the fewest beats are parameters (p_axis_percentiles,
%         p_axis_vary_deg, min_atrial_events; were module constants)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
% Flutter, fibrillation and no atrial activity have no beat-to-beat P axis to vary.
if ischar(activity) && any(strcmp(activity, {'fibrillation', 'flutter', 'none'}))
    tf = false;
    return
end
tf = [];
if ~any(strcmp(v.leads, 'I')) || ~any(strcmp(v.leads, 'aVF'))
    return
end
x1 = v.lead('I');
x2 = v.lead('aVF');
n = numel(x1);
% Frontal P axis of every beat with a P wave long enough to measure.
ang = zeros(1, 0);
for i = 1 : numel(v.beats)
    on = detections_12lead_number(v.beats(i).points, 'p_onset');
    off = detections_12lead_number(v.beats(i).points, 'p_offset');
    if isnan(on) || isnan(off) || off - on < c.min_segment_samples
        continue
    end
    % The P window is clipped at the record start; a P wave wholly before it is skipped.
    a0 = max(round(on - 1), 0);                 % 0-based start
    b0 = max(round(off - 1) + 1, 0);            % 0-based, exclusive
    if b0 - a0 < c.min_segment_samples
        continue
    end
    s1 = x1(a0 + 1 : min(b0, n));
    s2 = x2(a0 + 1 : min(b0, n));
    % Net areas from the P onset level; gain 1: the plain atan2(aVF, I) without the hexaxial gain of aVF, the
    % reading p_axis_vary_deg applies to.
    ax = ecg_frontal_axis(sum(s1 - s1(1)), sum(s2 - s2(1)), 'augmented_gain', 1.0);
    if ~isnan(ax)                                % zero net area in both leads: no axis
        ang(end + 1) = ax; %#ok<AGROW>
    end
end
if numel(ang) < p.min_atrial_events
    return
end
% Robust range of the axes: the spread between two percentiles ignores the outlying beats on each side.
q = np_percentile(ang, p.p_axis_percentiles);
tf = q(2) - q(1) > p.p_axis_vary_deg;
end
