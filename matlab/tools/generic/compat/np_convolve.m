function y = np_convolve(a, v, mode)
% np_convolve - Discrete linear convolution with numpy.convolve modes.
%
%   The convolution of two vectors with numpy.convolve's three modes:
%   'full' (length na + nv - 1, the default), 'same' (length max(na, nv),
%   the full result from 0-based index floor((min(na, nv) - 1) / 2)) and
%   'valid' (length max(na, nv) - min(na, nv) + 1). As in numpy the longer
%   vector sets the 'same' and 'valid' lengths whatever the argument order,
%   whereas MATLAB's conv(a, v, shape) follows the first argument (and its
%   'valid' result is empty when a is the shorter one).
%
%   The full convolution is computed once with conv; 'same' and 'valid'
%   are then centered slices of it, so all three modes share the same
%   arithmetic.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   y = np_convolve(a, v)
%   y = np_convolve(a, v, mode)
%
% Inputs:
%   a, v: Non-empty numeric vectors (any orientation).
%   mode (optional): 'full' (default), 'same' or 'valid'.
%
% Outputs:
%   y: Row vector of length na + nv - 1 ('full'), max(na, nv) ('same') or
%       max(na, nv) - min(na, nv) + 1 ('valid').
%
% Example:
%   % Smooth an ECG lead with a 5-sample moving average, keeping its length
%   ecg = sin(2 * pi * (0 : 499) / 250) + 0.1 * randn(1, 500);
%   y = np_convolve(ecg, ones(1, 5) / 5, 'same');
%
% References:
%   numpy.convolve: https://numpy.org/doc/stable/reference/generated/numpy.convolve.html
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

if nargin < 3 || isempty(mode)
    mode = 'full';
end
if ~isnumeric(a) || ~isnumeric(v)
    error('np_convolve:input', 'a and v must be numeric vectors');
end
if isempty(a)
    error('np_convolve:empty', 'a cannot be empty');
end
if isempty(v)
    error('np_convolve:empty', 'v cannot be empty');
end
if ~isvector(a) || ~isvector(v)
    error('np_convolve:input', 'a and v must be numeric vectors');
end
% Work on rows; the longer length L and the shorter m set the slices.
a = double(a(:).');
v = double(v(:).');
na = numel(a); nv = numel(v);
full = conv(a, v);
L = max(na, nv); m = min(na, nv);
switch lower(char(mode))
    case 'full'
        y = full;
    case 'same'
        % Centered on the full result, numpy's offset (m - 1) // 2.
        s = floor((m - 1) / 2);
        y = full(s + 1 : s + L);
    case 'valid'
        % Only the lags where the shorter vector lies entirely inside the longer.
        y = full(m : L);
    otherwise
        error('np_convolve:mode', 'mode must be ''full'', ''same'' or ''valid''');
end
end
