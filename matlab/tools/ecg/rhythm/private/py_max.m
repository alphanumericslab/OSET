function m = py_max(v)
% py_max - Largest value of a non-empty vector as Python max() finds it (a later value wins only when greater).
%
%   Used where the MATLAB port must reproduce the Python result exactly.
%   With NaN values the result depends on their order, as in Python (NaN
%   compares false): a leading NaN is returned, a later one is skipped.
%
% Syntax:
%   m = py_max(v)
%
% Inputs:
%   v: Non-empty numeric vector.
%
% Outputs:
%   m: The value Python max(list(v)) returns.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

m = v(1);
for i = 2 : numel(v)
    if v(i) > m
        m = v(i);
    end
end
end
