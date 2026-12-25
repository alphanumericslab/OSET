function v = vec(x)
% vec - A sequence as a row vector of doubles (empty for []).
%
%   Private helper of the rhythm functions (_rhythm_common.vec of the Python
%   version): the inputs of the per-beat functions are accepted in any
%   orientation and handled as row vectors of doubles (logical values become
%   0 and 1).
%
% Syntax:
%   v = vec(x)
%
% Inputs:
%   x: Numeric or logical vector, any orientation, or [].
%
% Outputs:
%   v: 1 x n double row vector.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

v = reshape(double(x), 1, []);
end
