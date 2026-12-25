function ax = rhythm12_frontal_axis(v, on, off)
% rhythm12_frontal_axis - Frontal QRS axis (deg) of a beat, for the beat-to-beat axis alternation of bidirectional VT in rhythm_analysis_12lead.
%
%   atan2 of the net QRS areas (from the QRS onset level) in aVF and I of the
%   filtered signal. [] without I or aVF or QRS points, or when both net
%   areas are zero. Port of rhythm_analysis_12lead._frontal_axis.
%
% Syntax:
%   ax = rhythm12_frontal_axis(v, on, off)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   on, off: QRS onset and offset of the beat (1-based samples)
%
% Outputs:
%   ax: The axis (deg), or []
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

ax = [];
if ~any(strcmp(v.leads, 'I')) || ~any(strcmp(v.leads, 'aVF')) || ~(isfinite(on) && isfinite(off)) || off <= on
    return
end
x1 = v.lead('I');
x2 = v.lead('aVF');
a = max(round(on - 1), 0);         % clipped at the record start: a negative index counts from the end (0-based)
b = max(round(off - 1) + 1, 0);    % 0-based, exclusive
if b <= a
    return
end
s1 = x1(a + 1 : min(b, numel(x1)));
s2 = x2(a + 1 : min(b, numel(x2)));
% gain 1: the plain atan2(aVF, I) without the hexaxial gain of aVF, the reading bidirectional_axis_deg applies to
d = ecg_frontal_axis(sum(s1 - s1(1)), sum(s2 - s2(1)), 'augmented_gain', 1.0);
if ~isnan(d)
    ax = d;
end
end
