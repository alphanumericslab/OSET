function y = np_geomspace(start, stop, num)
% np_geomspace - Numbers evenly spaced on a log scale (numpy.geomspace).
%
%   num samples of a geometric progression from start to stop (both
%   included), computed as numpy.geomspace does: 10 .^ np_linspace(log10(|start|),
%   log10(|stop|), num) with the sign of start, the first and the last samples
%   set to start and stop exactly. As in numpy, endpoints of opposite signs
%   give NaN inside the sequence.
%
%   Typical use: logarithmically spaced frequency grids (e.g. for spectra
%   or filter banks of biosignals).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   y = np_geomspace(start, stop)
%   y = np_geomspace(start, stop, num)
%
% Inputs:
%   start, stop: Nonzero real scalars, the first and last samples.
%   num (optional): Number of samples, a non-negative integer. Default 50.
%
% Outputs:
%   y: 1 x num row vector.
%
% Example:
%   f = np_geomspace(0.5, 40, 25);   % 25 frequencies from 0.5 to 40 Hz
%
% References:
%   numpy.geomspace: https://numpy.org/doc/stable/reference/generated/numpy.geomspace.html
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
if ~isscalar(start) || ~isscalar(stop) || ~isnumeric(start) || ~isnumeric(stop) || ~isreal(start) || ~isreal(stop)
    error('np_geomspace:input', 'start and stop must be real numeric scalars');
end
if start == 0 || stop == 0
    error('np_geomspace:zero', 'Geometric sequence cannot include zero');
end
% Factor out the sign of start so that the logarithms are taken of
% positive numbers (a stop of the other sign has no real logarithm).
start = double(start); stop = double(stop);
sgn = sign(start);
start = start / sgn;
stop = stop / sgn;
ls = log10(start);
if stop > 0
    le = log10(stop);
else
    le = NaN;                     % numpy: log10 of a negative number
end
y = 10 .^ np_linspace(ls, le, num);
% Pin the endpoints, which 10 .^ log10(.) may not return exactly.
if num > 0
    y(1) = start;
    if num > 1
        y(end) = stop;
    end
end
y = y * sgn;
end
