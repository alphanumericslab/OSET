function out = monotone(values, index, increasing, tol)
% monotone - Runs of two or more consecutive values, each step rising (falling) by more than tol.
%
%   rhythm_runs._monotone of the Python version. A run needs at least one
%   step (two values); 'more than tol' makes tol the smallest change counted
%   (0: strictly rising or falling). Runs do not overlap, so each beat counts
%   once.
%
% Syntax:
%   out = monotone(values, index, increasing, tol)
%
% Inputs:
%   values: 1 x n series.
%   index: 1 x n beat index of every value.
%   increasing: Rising (true) or falling runs.
%   tol: Smallest step, in the series unit.
%
% Outputs:
%   out: m x 2 matrix of [beat index of the first value (from index), number of values].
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
len = 0;
% A step continues the run only between consecutive beats (index differs by 1) and when it exceeds tol.
for k = 1 : numel(values)
    step_ok = k > 1 && index(k) == index(k - 1) + 1;
    if step_ok
        if increasing
            step_ok = (values(k) - values(k - 1)) > tol;
        else
            step_ok = (values(k - 1) - values(k)) > tol;
        end
    end
    if step_ok
        len = len + 1;
    else
        % Close the current run (one value is no run) and start a new one at this value.
        if ~isempty(start) && len >= 2
            out(end + 1, :) = [index(start), len]; %#ok<AGROW>
        end
        start = k;
        len = 1;
    end
end
% The run still open at the end of the series.
if ~isempty(start) && len >= 2
    out(end + 1, :) = [index(start), len];
end
end
