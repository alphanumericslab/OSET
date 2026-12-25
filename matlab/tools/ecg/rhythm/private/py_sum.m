function s = py_sum(v)
% py_sum - Sum of a vector added left to right, as Python sum() of a list does.
%
%   MATLAB sum may add in blocks; the left-to-right order makes the sums
%   (and the SD of near-constant intervals) the same as the Python version's.
%
% Syntax:
%   s = py_sum(v)
%
% Inputs:
%   v: Numeric vector.
%
% Outputs:
%   s: The sum (0 for an empty vector).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

s = 0;
for i = 1 : numel(v)
    s = s + v(i);
end
end
