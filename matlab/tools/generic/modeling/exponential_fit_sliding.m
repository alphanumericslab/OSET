function [rate, fit] = exponential_fit_sliding(x, wlen, fs, causal)
% exponential_fit_sliding - Local exponential growth or decay rate of a positive signal, by log-linear regression in a sliding window.
%
%   In every window of wlen samples the model x(t) = a exp(g t) is fitted
%   by a least-squares line to log(x): the slope of the line is the rate g.
%   It is the growth (g > 0) or decay (g < 0) rate of a quantity that
%   changes by a constant ratio per unit of time, such as a recovery or
%   washout curve, the envelope of a damped oscillation or a case count;
%   1 / |g| is the time constant and log(2) / |g| the doubling time or
%   half-life.
%
% Syntax:
%   [rate, fit] = exponential_fit_sliding(x, wlen)
%   [rate, fit] = exponential_fit_sliding(x, wlen, fs, causal)
%
% Inputs:
%   x: Signal (vector, any orientation; any units), strictly positive and
%       without NaN.
%   wlen: Window length (samples), from 2 to the number of samples. For a
%       centered window (causal false) an even value is increased by one.
%   fs (optional): Sampling frequency (Hz, or samples per time unit), > 0.
%       Default 1 (the rate is then per sample).
%   causal (optional): true (default): the window ends at each sample (the
%       rate uses the past only and lags a change by about half a window);
%       false: the window is centered on the sample.
%
% Outputs:
%   rate: Rate g at each sample (1 x numel(x) row vector; 1/s when fs is in
%       Hz, otherwise per time unit of fs); NaN where the window is
%       incomplete (the first wlen - 1 samples of a causal window; the
%       first and last (wlen - 1) / 2 samples of a centered one).
%   fit: Value of the fitted exponential at each sample (row vector; units
%       of x); NaN where the window is incomplete.
%
% Notes:
%   - The regression on the logarithm is the maximum-likelihood fit for
%     multiplicative (log-normal) noise. With additive noise the logarithm
%     weights the small samples more, and the rate of a decaying signal is
%     biased when the signal approaches the noise level.
%   - Errors: 'exponential_fit_sliding:x' (not strictly positive and
%     finite), 'exponential_fit_sliding:wlen' (not an integer between 2 and
%     the number of samples), 'exponential_fit_sliding:fs' (not positive).
%   - The Python exponential_fit_sliding gives the same results.
%
% Example:
%   t = (0 : 99) / 10;
%   [rate, fit] = exponential_fit_sliding(3 * exp(-0.4 * t), 11, 10);
%   rate(end)   % -0.4
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(fs), fs = 1; end
if nargin < 4 || isempty(causal), causal = true; end
x = double(x(:)');
if isempty(x) || ~all(x > 0) || ~all(isfinite(x))
    error('exponential_fit_sliding:x', 'x should be strictly positive and finite.');
end
if ~isnumeric(wlen) || ~isscalar(wlen) || ~isreal(wlen) || wlen ~= round(wlen)
    error('exponential_fit_sliding:wlen', 'wlen should be an integer between 2 and the number of samples.');
end
wlen = double(wlen);
if ~causal && mod(wlen, 2) == 0
    wlen = wlen + 1; % a centered window has an odd length
end
if wlen < 2 || wlen > numel(x)
    error('exponential_fit_sliding:wlen', 'wlen should be an integer between 2 and the number of samples.');
end
if ~(fs > 0)
    error('exponential_fit_sliding:fs', 'fs should be positive.');
end

% An exponential is a line in the logarithm: one regression per window
n = numel(x);
num = n - wlen + 1;
y = log(x);
windows = y((0 : num - 1)' + (1 : wlen)); % one window per row
t = (0 : wlen - 1)' - (wlen - 1) / 2; % centered, so the slope and the mean decouple

% Least-squares slope (per sample) and mean of each window
slope = (windows * t / (t' * t))';
level = mean(windows, 2)';

% Position of the output sample in the window: its end (causal) or its center
if causal
    at = (wlen - 1) / 2; start = wlen;
else
    at = 0; start = (wlen - 1) / 2 + 1;
end
rate = nan(1, n);
fit = nan(1, n);
rate(start : start + num - 1) = slope * fs;
fit(start : start + num - 1) = exp(level + slope * at);
end
