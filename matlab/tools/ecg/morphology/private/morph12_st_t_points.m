function [t_start, t_peak, t_offset, absent] = morph12_st_t_points(pts)
% morph12_st_t_points - The T points of a lead's average beat (port of _t_points of ecg_morphology_st_t_12lead).
%
%   T onset, T peak and T offset, each NaN when not a number; absent is true
%   when the delineator delivers the T wave as absent (field t_peak present
%   and []), as opposed to not delineated (no t_peak field).
%
% Syntax:
%   [t_start, t_peak, t_offset, absent] = morph12_st_t_points(pts)
%
% Inputs:
%   pts: The point struct of a lead's average beat (delineator naming,
%       1-based samples)
%
% Outputs:
%   t_start, t_peak, t_offset: T onset, T peak, T offset (1-based samples;
%       NaN when not a number)
%   absent: Logical, the T wave is delivered as absent
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Absent (the field is there but empty) differs from not delineated (no field at all).
absent = isstruct(pts) && isfield(pts, 't_peak') && isempty(pts.t_peak);
t_start = number_or_nan(pts, 't_onset');
t_peak = number_or_nan(pts, 't_peak');
t_offset = number_or_nan(pts, 't_offset');
end

function x = number_or_nan(pts, name)
% number_or_nan - The numeric field name of pts, or NaN when it is absent, empty or not a
% number (detections_12lead_number decides what counts as a number).
[x, ok] = detections_12lead_number(pts, name);
if ~ok
    x = NaN;
end
end
