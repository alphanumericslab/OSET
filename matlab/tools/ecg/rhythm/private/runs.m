function out = runs(flags)
% runs - Runs of consecutive true values as [start, length] rows (1-based starts).
%
%   A run starts at a true value after a false one (or at the first value)
%   and ends before the next false value. MATLAB port of rhythm_runs._runs.
%
% Syntax:
%   out = runs(flags)
%
% Inputs:
%   flags: Logical vector, one flag per beat (any orientation).
%
% Outputs:
%   out: m x 2 matrix of [1-based start, length in beats], in time order.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

out = zeros(0, 2);
start = [];
% A false sentinel at the end closes a run that reaches the last beat.
f = [flags(:).', false];
for i = 1 : numel(f)
    if f(i) && isempty(start)
        start = i;
    elseif ~f(i) && ~isempty(start)
        out(end + 1, :) = [start, i - start]; %#ok<AGROW>
        start = [];
    end
end
end
