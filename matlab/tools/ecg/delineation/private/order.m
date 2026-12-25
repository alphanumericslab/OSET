function pt = order(pt)
% order - Removes the waves of a point struct that are out of order
%
%   A delineation that puts a wave's points out of their physiological order
%   is not trusted: the wave is removed (not delineated) rather than reported
%   with inconsistent bounds. A P wave must satisfy p_onset < p_peak <
%   p_offset <= qrs_onset; a T wave qrs_offset <= t_onset <= t_peak <=
%   t_offset (a T wave out of order takes its U wave with it, since the U wave
%   is searched after the T end); a U wave t_offset <= u_onset < u_peak <
%   u_offset. The fields of a wave out of order are removed; absent waves
%   (fields []) are kept as they are.
%
% Syntax:
%   pt = order(pt)
%
% Inputs:
%   pt: Struct of points (1-based samples; a field [] is an absent wave). A
%       present P (T) wave must come with all its points and the QRS onset
%       (offset)
%
% Outputs:
%   pt: The struct without the waves out of order
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); the Python
%       version also returns the names of the P, QRS and T points left
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% P wave: strictly increasing points, ending at or before the QRS onset.
if has(pt, 'p_onset') && ~(pt.p_onset < pt.p_peak && pt.p_peak < pt.p_offset && pt.p_offset <= pt.qrs_onset)
    pt = drop(pt, {'p_onset', 'p_peak', 'p_offset'});
end
% T wave: starting at or after the QRS end, its points non-decreasing (onset or end may coincide with the peak).
if has(pt, 't_peak') && ~(pt.qrs_offset <= pt.t_onset && pt.t_onset <= pt.t_peak && pt.t_peak <= pt.t_offset)
    pt = drop(pt, {'t_onset', 't_peak', 't_offset', 'u_onset', 'u_peak', 'u_offset'});
end
% U wave: after a present T end, strictly increasing points.
if has(pt, 'u_peak') && ~(has(pt, 't_offset') && pt.t_offset <= pt.u_onset && pt.u_onset < pt.u_peak ...
        && pt.u_peak < pt.u_offset)
    pt = drop(pt, {'u_onset', 'u_peak', 'u_offset'});
end
end

function tf = has(pt, k)
% The point k is delineated and present (not left out, not []).
tf = isfield(pt, k) && ~isempty(pt.(k));
end

function pt = drop(pt, names)
% Removes the fields names that pt has.
pt = rmfield(pt, names(isfield(pt, names)));
end
