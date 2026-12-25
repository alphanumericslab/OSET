function y = np_round(x)
% np_round - Round to the nearest integer, ties to even (numpy.round).
%
%   numpy.round (and Python's round) rounds halves to the nearest even
%   integer (2.5 -> 2, 3.5 -> 4, -0.5 -> -0), whereas MATLAB's round rounds
%   halves away from zero (2.5 -> 3). Ports must apply np_round to the same
%   value as the Python: a Python index is 0-based, so a fractional 1-based
%   MATLAB index i is rounded as np_round(i - 1) + 1, not np_round(i)
%   (the two differ at every half).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   y = np_round(x)
%
% Inputs:
%   x: Real numeric array (any size). NaN and Inf pass through.
%
% Outputs:
%   y: Double array of the size of x, rounded half to even.
%
% Example:
%   np_round([0.5 1.5 2.5 -2.5])   % returns [0 2 2 -2]
%
% References:
%   numpy.round: https://numpy.org/doc/stable/reference/generated/numpy.round.html
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~isnumeric(x) && ~islogical(x) || ~isreal(x)
    error('np_round:input', 'x must be a real numeric array');
end
x = double(x);
% Round normally, then redo the exact halves: 2 * round(x / 2) is the even
% neighbour (x / 2 is then an odd quarter-integer, which round does not tie).
y = round(x);
tie = abs(x - fix(x)) == 0.5;
y(tie) = 2 * round(x(tie) / 2);
end
