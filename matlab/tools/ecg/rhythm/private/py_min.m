function m = py_min(v)
% py_min - Smallest value of a non-empty vector as Python min() finds it (a later value wins only when smaller).
%
%   A left-to-right scan that replaces the current minimum only by a strictly
%   smaller value, as Python's built-in min() does; used where the MATLAB
%   port must reproduce the Python reference exactly. With NaN values the
%   result depends on their order, as in Python (NaN compares false): a
%   leading NaN is returned, a later one is skipped (MATLAB's min would
%   ignore every NaN).
%
% Syntax:
%   m = py_min(v)
%
% Inputs:
%   v: Non-empty numeric vector.
%
% Outputs:
%   m: The value Python min(list(v)) returns.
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
    if v(i) < m
        m = v(i);
    end
end
end
