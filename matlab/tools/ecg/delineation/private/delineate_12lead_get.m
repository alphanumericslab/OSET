function v = delineate_12lead_get(pts, name)
% delineate_12lead_get - One point of a point struct of the delineators, or []
%   when the point is absent ([] or NaN) or not delineated (field left out).
%
%   The point structs of the chain keep an absent wave ([]) apart from a wave not
%   delineated (field left out); this reads either as "no value" (the Python
%   pts.get(name) is None).
%
% Syntax:
%   v = delineate_12lead_get(pts, name)
%
% Inputs:
%   pts: Point struct {name: 1-based sample, [] (absent)}
%   name: Point name (e.g. 'qrs_onset')
%
% Outputs:
%   v: The sample (1-based), or []
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

v = [];
if isstruct(pts) && isfield(pts, name)
    v = pts.(name);
    if ~isempty(v) && ~isfinite(v)
        v = [];
    end
end
end
