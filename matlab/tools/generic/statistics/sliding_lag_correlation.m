function [corr, lag] = sliding_lag_correlation(x, y, wlen, max_lag, remove_mean)
% sliding_lag_correlation - Largest normalized cross-correlation of two signals, and its lag, in a sliding window.
%
%   At every sample n and every lag l in [-max_lag, max_lag], the two
%   segments x(m) and y(m + l) (m in a window of wlen samples centered on n)
%   are compared by their correlation coefficient,
%
%       r(n, l) = cov(x(m), y(m + l)) / (std(x(m)) std(y(m + l))),
%
%   and the lag with the largest absolute correlation is returned with its
%   correlation. Both segments are normalized by their own power, so the
%   gains of x and y have no effect and abs(r) <= 1. The function follows
%   slowly varying delays between two signals, such as the pulse transit
%   time between an ECG and a pulse wave, or the delay between two
%   respiration sensors.
%
% Syntax:
%   [corr, lag] = sliding_lag_correlation(x, y, wlen, max_lag)
%   [corr, lag] = sliding_lag_correlation(x, y, wlen, max_lag, remove_mean)
%
% Inputs:
%   x, y: Signals: vectors of the same length, in any orientation and in any
%       units (the units cancel in the correlation).
%   wlen: Window length (samples); an even value is increased by one, so
%       that the window is centered. At the ends of the record the window is
%       truncated to the available samples.
%   max_lag: Largest lag (samples), 0 <= max_lag < length of x.
%   remove_mean (optional): true (default): the mean of each segment is
%       removed (correlation coefficient). false: the segments are compared
%       as they are (normalized inner product), for signals that are already
%       zero-mean in every window (e.g. band-pass filtered).
%
% Outputs:
%   corr: Correlation at the selected lag, per sample (1 x N row vector, N
%       the length of x; unitless, in [-1, 1]); 0 where one of the two
%       segments is constant (or zero, with remove_mean false) at every lag.
%   lag: Selected lag (samples), per sample (1 x N row vector); positive
%       when y is delayed relative to x (y(n) resembles x(n - lag)). When
%       several lags give the same absolute correlation, the first one from
%       -max_lag is kept.
%
% Notes:
%   - Samples of y outside the record are taken as zero, so that the
%     correlations at the first and last max_lag samples are computed from
%     fewer nonzero products.
%   - The moving averages are computed from cumulative sums: the cost is
%     proportional to the number of samples times the number of lags,
%     whatever the window length. A segment whose variance is below 1e-12
%     times the variance of the whole signal is taken as constant (the
%     round-off level of the cumulative sums).
%   - Errors: 'sliding_lag_correlation:length' (x and y differ in length),
%     'sliding_lag_correlation:wlen', 'sliding_lag_correlation:max_lag'
%     (not an integer in its range).
%   - The Python sliding_lag_correlation gives the same results.
%
% Example:
%   % A band-limited noise delayed by 12 samples and scaled by 7
%   x = filter(ones(1, 20) / 20, 1, randn(1, 3000));
%   y = 7 * [zeros(1, 12), x(1 : end - 12)];
%   [corr, lag] = sliding_lag_correlation(x, y, 401, 30);
%   [lag(1500), corr(1500)]   % 12 and nearly 1
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5 || isempty(remove_mean)
    remove_mean = true;
end
x = double(x(:)');
y = double(y(:)');
n = numel(x);
if numel(y) ~= n
    error('sliding_lag_correlation:length', 'x and y must be vectors of the same length.');
end
is_integer = @(v) isnumeric(v) && isscalar(v) && isreal(v) && v == round(v);
if ~is_integer(wlen) || wlen < 1 || wlen > n
    error('sliding_lag_correlation:wlen', 'wlen must be a positive integer, at most the number of samples (%d).', n);
end
if ~is_integer(max_lag) || max_lag < 0 || max_lag >= n
    error('sliding_lag_correlation:max_lag', ...
        'max_lag must be a nonnegative integer smaller than the number of samples (%d).', n);
end
half = floor(double(wlen) / 2); % the window is 2 half + 1 samples: an even wlen is increased by one
max_lag = double(max_lag);

% Limits of the centered window, truncated at the ends of the record
hi = min((1 : n) + half, n);
lo = max((1 : n) - half, 1);
count = hi - lo + 1;

% Local mean and power of x, common to all the lags
if remove_mean
    mx = moving_average(x, lo, hi, count);
else
    mx = zeros(1, n);
end
vx = moving_average(x .^ 2, lo, hi, count) - mx .^ 2;

% Segments below the round-off level of the cumulative sums are constant
if remove_mean
    scale_x = mean(x .^ 2) - mean(x) ^ 2;
    scale_y = mean(y .^ 2) - mean(y) ^ 2;
else
    scale_x = mean(x .^ 2);
    scale_y = mean(y .^ 2);
end
tiny = 1e-12 * scale_x * scale_y;

corr = zeros(1, n);
lag = zeros(1, n);
for k = -max_lag : max_lag
    % shifted(m) = y(m + k), zero outside the record
    shifted = zeros(1, n);
    shifted(1 + max(0, -k) : n - max(0, k)) = y(1 + max(0, k) : n + min(0, k));

    % Covariance and variances over the same window, so that abs(r) <= 1 (Cauchy-Schwarz)
    if remove_mean
        ms = moving_average(shifted, lo, hi, count);
    else
        ms = zeros(1, n);
    end
    power = vx .* (moving_average(shifted .^ 2, lo, hi, count) - ms .^ 2);
    r = (moving_average(x .* shifted, lo, hi, count) - mx .* ms) ./ sqrt(max(power, tiny));
    r(~(power > tiny)) = 0; % one of the segments is constant

    % Keep the lag of the largest absolute correlation at each sample (the first one in a tie)
    better = abs(r) > abs(corr);
    corr(better) = r(better);
    lag(better) = k;
end
corr = min(max(corr, -1), 1);
end

function m = moving_average(v, lo, hi, count)
% Mean of v over the window lo..hi of each sample. Cumulative sums: the cost does not depend on the window length
c = [0, cumsum(v)];
m = (c(hi + 1) - c(lo)) ./ count;
end
