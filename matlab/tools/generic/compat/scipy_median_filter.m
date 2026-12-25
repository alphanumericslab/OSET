function y = scipy_median_filter(x, k)
% scipy_median_filter - Sliding median along the samples with scipy.ndimage.median_filter semantics (mode='nearest').
%
%   The median of each window of k samples along the rows of x, as
%   scipy.ndimage.median_filter(x, size=(1, k), mode='nearest') (size=k
%   for a vector): the edges are extended by replicating the first and the
%   last sample, and the window of sample t covers t - floor(k/2) to
%   t + k - 1 - floor(k/2). For an even k scipy returns the upper of the
%   two middle values (rank floor(k/2) of the sorted window, 0-based), not
%   their mean as MATLAB's median and movmedian do. A window containing
%   NaN gives NaN here; scipy's result on NaN input depends on its
%   selection algorithm (often a finite value) and is not reproduced.
%   Typical use: baseline wander estimation of the ECG (cascaded median
%   filters of about 200 ms and 600 ms).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   y = scipy_median_filter(x, k)
%
% Inputs:
%   x: Signal, channels x samples (filtered along the rows); a vector of
%       either orientation is filtered along its length. Any amplitude unit.
%   k: Window length (samples), a positive integer (k = 1 returns x).
%
% Outputs:
%   y: Filtered signal, the size of x (a row vector for a vector x). Units of x.
%
% Example:
%   % Baseline wander of an ECG at 500 Hz, removed by two median filters
%   fs = 500; ecg = randn(1, 5000);
%   bl = scipy_median_filter(scipy_median_filter(ecg, 101), 301);
%   y = ecg - bl;
%
% References:
%   scipy.ndimage.median_filter: https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.median_filter.html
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

if ~isnumeric(x) || ~isreal(x) || ~ismatrix(x)
    error('scipy_median_filter:x', 'x must be a real numeric vector or matrix (channels x samples)');
end
if ~isnumeric(k) || ~isscalar(k) || ~isreal(k) || k < 1 || k ~= fix(k)
    error('scipy_median_filter:k', 'k must be a positive integer');
end
x = double(x);
if isvector(x)
    x = x(:).';
end
if isempty(x) || k == 1
    y = x;
    return
end
% Replicate the edge samples (mode='nearest'): hl before, hr after.
hl = floor(k / 2);
hr = k - 1 - hl;
xp = [repmat(x(:, 1), 1, hl), x, repmat(x(:, end), 1, hr)];
% Odd k: the middle element, which movmedian gives on the padded signal.
if mod(k, 2) == 1
    y = movmedian(xp, k, 2, 'Endpoints', 'discard');
    return
end
% even k: the element of rank k/2 (0-based) of each sorted window
[nc, n] = size(x);
y = zeros(nc, n);
idx = (0 : k - 1).' + (1 : n);               % k x n window indexes into xp
for c = 1 : nc
    v = xp(c, :);
    win = reshape(v(idx), k, n);
    s = sort(win, 1);
    y(c, :) = s(hl + 1, :);
    y(c, any(isnan(win), 1)) = NaN;
end
end
