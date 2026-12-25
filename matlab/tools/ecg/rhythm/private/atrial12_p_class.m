function cls = atrial12_p_class(v, activity, evidence, min_uv, notch_params)
% atrial12_p_class - The P-wave class of a delineated 12-lead ECG (atrial_activity_12lead): 'normal', 'inverted', 'notched', 'none' or [].
%
%   The record's P-wave class after the Emory report ('Normal: Upright
%   (positive) and uniform; Inverted: Negative; Notched: P''; None: Rhythm is
%   junctional or ventricular'); port of _p_class of the Python version.
%   'none' in fibrillation, flutter or without atrial
%   activity. With discrete P waves and a P wave in the average beat, its
%   polarity in lead II (sinus origin is 'P positive in II'): the largest
%   deviation from the P-onset level between the P onset and end, at least
%   min_uv (uV, the CSE minimum wave). 'inverted' when negative; when
%   positive, 'notched' when the P wave of II has a notch (p_wave_notches,
%   notch_params; 'Notched: P'' read as a notched P wave), else 'normal' when
%   the P waves are of one morphology ('uniform') or time-locked. [] otherwise
%   (P waves not time-locked, a P wave too small in II, no lead II). 'buried'
%   and 'retrograde' P waves are not detected.
%
% Syntax:
%   cls = atrial12_p_class(v, activity, evidence, min_uv, notch_params)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   activity: The type of atrial activity (char or [])
%   evidence: The evidence struct of atrial12_classify, or [] / struct()
%   min_uv: Smallest P deflection in lead II that has a polarity (uV)
%   notch_params: Overrides of the p_wave_notches defaults (struct or [])
%
% Outputs:
%   cls: 'normal', 'inverted', 'notched', 'none' or []
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
if ischar(activity) && any(strcmp(activity, {'fibrillation', 'flutter', 'none'}))
    cls = 'none';
    return
end
cls = [];
g = v.detection_points;
k = find(strcmp(v.leads, 'II'), 1);
g_on = detections_12lead_number(g, 'p_onset');
g_off = detections_12lead_number(g, 'p_offset');
if ~isequal(activity, 'discrete_p') || isempty(v.avg) || isempty(k) || isnan(g_on) || isnan(g_off)
    return
end
x = double(v.avg(k, :));
% P segment of lead II of the average beat, the onset clipped at the window start (0-based bounds, as in the
% Python version), taken relative to its onset level.
on0 = max(round(g_on - 1), 0);
off0 = round(g_off - 1);
seg = x(on0 + 1 : min(max(off0 + 1, 0), numel(x)));
if ~isempty(seg)
    seg = seg - seg(1);
end
if numel(seg) < c.min_segment_samples || max(abs(seg)) < min_uv
    return
end
% Polarity: the sign of the largest deviation from the onset level.
[~, i] = max(abs(seg));
if seg(i) < 0
    cls = 'inverted';
    return
end
% An upright P wave: notched when p_wave_notches finds a notch, else normal only when the P waves are of one
% morphology or time-locked to the QRS.
r = detections_12lead_morph(@p_wave_notches, x, v.fs, on0 + 1, off0 + 1, notch_params);
if isempty(r)
    return
end
if r.any_notch
    cls = 'notched';
    return
end
if flag(evidence, 'consistent') || flag(evidence, 'locked')
    cls = 'normal';
end
end

function tf = flag(s, name)
% flag - True when the evidence struct s has the field name set to true; a
% missing field, [] or a non-struct evidence is false.
tf = isstruct(s) && isfield(s, name) && isequal(s.(name), true);
end
