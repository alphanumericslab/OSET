function amp = rhythm12_p_amplitude_avf(v)
% rhythm12_p_amplitude_avf - Largest positive and largest negative P deflection in aVF of the average beat (uV), for Minnesota's 'inverted or flat in aVF' test of the sinus P wave in rhythm_analysis_12lead.
%
%   Private helper of rhythm_analysis_12lead (_p_amplitude_avf of the
%   Python version). The sinus P wave is upright in lead aVF (the atrial
%   depolarisation runs from the sinus node down towards the AV node); a P
%   wave inverted or flat there suggests an ectopic (low atrial or
%   junctional) origin. The aVF lead of the average beat is cut from the P
%   onset to the P offset (both included, clipped to the beat), referred to
%   its value at the P onset, and the largest excursions above and below
%   that level are returned; the caller compares them with its amplitude
%   limits. Both deflections are >= 0. [] without aVF, without an average
%   beat, without P onset or offset, or with a P wave shorter than
%   min_segment_samples (detections_12lead_constants, 3 samples).
%
% Syntax:
%   amp = rhythm12_p_amplitude_avf(v)
%
% Inputs:
%   v: The delineation view (detections_12lead_view), with the leads, the
%       average beat (leads x samples, uV) and its detection points (1-based
%       samples of the average beat)
%
% Outputs:
%   amp: [largest positive, largest negative] deflection (uV), or []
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
gp = v.detection_points;
amp = [];
k = find(strcmp(v.leads, 'aVF'), 1);
if isempty(k) || isempty(v.avg) || ~is_point(gp, 'p_onset') || ~is_point(gp, 'p_offset')
    return
end
x = v.avg(k, :);
% The P wave of aVF, from the onset to the offset inclusive, clipped to the beat (0-based bounds, as in the Python
% version; the end exclusive).
s = x(max(round(gp.p_onset - 1), 0) + 1 : min(max(round(gp.p_offset - 1) + 1, 0), numel(x)));
if numel(s) < c.min_segment_samples
    return
end
% Deflections from the P onset level.
s = s - s(1);
amp = [max(s), -min(s)];
end

function tf = is_point(s, name)
% is_point - True when the struct s has a non-empty field name (the point was delineated; dict.get(name) is not
% None in the Python version).
tf = isstruct(s) && isfield(s, name) && ~isempty(s.(name));
end
