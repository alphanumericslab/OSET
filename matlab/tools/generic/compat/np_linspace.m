function y = np_linspace(start, stop, num)
% np_linspace - Evenly spaced numbers with numpy.linspace arithmetic.
%
%   num evenly spaced samples from start to stop (both included), computed
%   as numpy.linspace does: k * step + start with step = (stop - start) /
%   (num - 1), the last sample set to stop exactly (and k / (num - 1) *
%   (stop - start) + start when the step underflows to zero). MATLAB's
%   linspace uses another formula, whose samples may differ in the last bit.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   y = np_linspace(start, stop)
%   y = np_linspace(start, stop, num)
%
% Inputs:
%   start, stop: Real scalars, the first and last samples.
%   num (optional): Number of samples, a non-negative integer. Default 50
%       (numpy's default).
%
% Outputs:
%   y: 1 x num row vector.
%
% Example:
%   t = np_linspace(0, 10, 5001);   % 10 s time axis sampled at 500 Hz
%
% References:
%   numpy.linspace: https://numpy.org/doc/stable/reference/generated/numpy.linspace.html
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

if nargin < 3 || isempty(num)
    num = 50;
end
if ~isscalar(start) || ~isscalar(stop) || ~isreal(start) || ~isreal(stop) || ~isnumeric(start) || ~isnumeric(stop)
    error('np_linspace:input', 'start and stop must be real numeric scalars');
end
if ~isscalar(num) || ~isnumeric(num) || num < 0 || num ~= fix(num)
    error('np_linspace:num', 'Number of samples, %g, must be a non-negative integer.', num);
end
% numpy's arithmetic: k * step + start, with k / div * delta as the
% fallback when the step underflows (tiny spans over many samples).
start = double(start); stop = double(stop);
k = 0 : num - 1;
div = num - 1;
delta = stop - start;
if div > 0
    step = delta / div;
    if step == 0
        y = (k / div) * delta + start;
    else
        y = k * step + start;
    end
    y(end) = stop;                % the endpoint exactly, free of rounding
else
    y = k * delta + start;        % num = 1: [start]; num = 0: empty
end
end
