function y = scipy_filtfilt(b, a, x, padlen)
% scipy_filtfilt - Zero-phase forward-backward filtering with scipy.signal.filtfilt semantics.
%
%   Filters x forward and backward with the transfer function b / a along
%   the samples, as scipy.signal.filtfilt with padtype='odd' and
%   method='pad': x is extended at both ends by padlen samples of odd
%   reflection, each pass (scipy_lfilter) starts from the steady state
%   scipy_lfilter_zi(b, a) scaled by the first sample of its input, and the
%   extension is cut off.
%   The default padlen is scipy's: 3 * max(numel(a), numel(b)). Each pass
%   reproduces scipy's lfilter rounding (fused multiply-adds). MATLAB's
%   filtfilt uses another extension (3 * (max(numel(a), numel(b)) - 1)) and
%   other initial conditions, so its edges differ from scipy's.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   y = scipy_filtfilt(b, a, x)
%   y = scipy_filtfilt(b, a, x, padlen)
%
% Inputs:
%   b, a: Numerator and denominator coefficients (vectors; a(1) ~= 0 after
%       leading zeros).
%   x: Signal, channels x samples (filtered along the rows); a vector of
%       either orientation is filtered along its length.
%   padlen (optional): Number of samples of odd extension at each end
%       (0: none). Default [] (3 * max(numel(a), numel(b))). x must be longer
%       than padlen.
%
% Outputs:
%   y: Filtered signal, the size of x (a row vector for a vector x).
%
% Example:
%   % Zero-phase 50 Hz notch on an ECG lead sampled at 500 Hz
%   fs = 500; ecg = randn(1, 5000);
%   [b, a] = scipy_iirnotch(50, 30, fs);
%   y = scipy_filtfilt(b, a, ecg);
%
% References:
%   scipy.signal.filtfilt: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.filtfilt.html
%   Gustafsson F. Determining the initial states in forward-backward
%   filtering. IEEE Trans Signal Process. 1996;44(4):988-992, doi:10.1109/78.492552.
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

if ~isnumeric(b) || ~isnumeric(a) || ~(isvector(b) || isscalar(b)) || ~(isvector(a) || isscalar(a)) || isempty(b) || isempty(a)
    error('scipy_filtfilt:input', 'b and a must be non-empty numeric vectors');
end
if ~isnumeric(x) || ~isreal(x) || ~ismatrix(x)
    error('scipy_filtfilt:x', 'x must be a real numeric vector or matrix (channels x samples)');
end
b = double(b(:).');
a = double(a(:).');
x = double(x);
if isvector(x)
    x = x(:).';
end
if nargin < 4 || isempty(padlen)
    padlen = 3 * max(numel(a), numel(b));
end
if ~isscalar(padlen) || padlen < 0 || padlen ~= fix(padlen)
    error('scipy_filtfilt:padlen', 'padlen must be a non-negative integer');
end
n = size(x, 2);
if n <= padlen
    error('scipy_filtfilt:short', 'The length of the input vector x must be greater than padlen, which is %d.', padlen);
end
% Odd extension: point reflection about the end samples, which continues
% the local level and slope and so limits the edge transients.
if padlen > 0
    ext = [2 * x(:, 1) - x(:, padlen + 1 : -1 : 2), x, 2 * x(:, n) - x(:, n - 1 : -1 : n - padlen)];
else
    ext = x;
end
% Leading zeros of a are dropped (scipy_lfilter needs a(1) ~= 0).
while numel(a) > 1 && a(1) == 0
    a = a(2 : end);
end
% Forward then backward pass, each started at the steady state of its
% first input sample, then the extension removed.
zi = scipy_lfilter_zi(b, a);
zi = zi(:).';
u = scipy_lfilter(b, a, ext, ext(:, 1) * zi);
u = fliplr(u);
u = scipy_lfilter(b, a, u, u(:, 1) * zi);
u = fliplr(u);
y = u(:, padlen + 1 : end - padlen);
end
