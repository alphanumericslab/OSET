function tf = usable_variance(v)
% usable_variance - A variance the BLUE fusion can weight: finite and > 0 (a
%   zero variance has no finite inverse-variance weight).
%
% Syntax:
%   tf = usable_variance(v)
%
% Inputs:
%   v: Variance (units^2), any numeric array
%
% Outputs:
%   tf: Logical array of the size of v
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); moved from
%       ecg/delineation/private to generic/statistics/private with the generic
%       fusion_blue
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tf = isfinite(v) & v > 0;
end
