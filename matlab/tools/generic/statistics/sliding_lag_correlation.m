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
%   - The moments of each window are summed about a sample of the window
%     itself, over the samples of the window only, so that an offset, a step
%     or a drift of x or y costs no precision; the cost is proportional to
%     the number of samples times the number of lags, whatever the window
%     length. With remove_mean, a segment whose standard deviation is not
%     above the rounding error of its values (the machine epsilon times
%     their magnitude) is taken as constant.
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
%   2026 (v5.1.1): The window sums are computed about a sample of each
%       window: an offset, a step or a drift no longer costs precision.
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

% Deviations of x from the reference of each window, their sum and the energy of the segment (about its mean with
% remove_mean), common to all the lags
w = centered_windows(n, half);
[x_before, x_after, x_sum, x_energy, x_varies] = segments(x, w, remove_mean);

corr = zeros(1, n);
lag = zeros(1, n);
for k = -max_lag : max_lag
    % shifted(m) = y(m + k), zero outside the record
    shifted = zeros(1, n);
    shifted(1 + max(0, -k) : n - max(0, k)) = y(1 + max(0, k) : n + min(0, k));

    % Covariance and energies over the same window, so that abs(r) <= 1 (Cauchy-Schwarz)
    [y_before, y_after, y_sum, y_energy, y_varies] = segments(shifted, w, remove_mean);
    cross = window_sum(x_before .* y_before, x_after .* y_after, w) - x_sum .* y_sum ./ w.count;
    r = zeros(1, n); % stays zero where one of the segments is constant
    ok = x_varies & y_varies;
    r(ok) = cross(ok) ./ (sqrt(x_energy(ok)) .* sqrt(y_energy(ok)));

    % Keep the lag of the largest absolute correlation at each sample (the first one in a tie)
    better = abs(r) > abs(corr);
    corr(better) = r(better);
    lag(better) = k;
end
corr = min(max(corr, -1), 1); % rounding only: abs(r) <= 1
end

function w = centered_windows(n, half)
% Layout for the sums over the centered windows i - half : i + half of the n samples of a record, truncated at its
% ends, without differences of long cumulative sums. The record is cut in blocks of one window length. A window
% covers the end of one block and the start of the next one, so its sum is a sum from the block limit backward plus
% one from the block limit forward, of samples of this window only. The sample at the block limit (the last sample
% of the record when the limit is past it) is in the window: it is the reference that is subtracted from the
% samples, so that an offset, a step or a drift elsewhere in the record does not affect the precision.
w.n = n;
w.half = half;
w.wlen = 2 * half + 1;
num = ceil((n + half) / w.wlen); % number of block limits, at the samples 1, 1 + wlen, 1 + 2 wlen, ...
w.size = [w.wlen, num + 1]; % one block of zeros before the record
w.limits = min((0 : num - 1) * w.wlen + 1, n);
w.count = min((1 : n) + half, n) - max((1 : n) - half, 1) + 1;
end

function [before, after, total, energy, varies] = segments(v, w, remove_mean)
% Blocks before and after each block limit (zero outside the record), minus the reference sample with remove_mean;
% sum of these deviations over the window of each sample, energy of the segment, and whether it varies
ref = zeros(1, numel(w.limits));
if remove_mean
    ref = v(w.limits);
end
inside = w.wlen + (1 : w.n);
blocks = zeros(w.size);
blocks(inside) = v;
valid = zeros(w.size);
valid(inside) = 1;
before = (blocks(:, 1 : end - 1) - ref) .* valid(:, 1 : end - 1);
after = (blocks(:, 2 : end) - ref) .* valid(:, 2 : end);
total = zeros(1, w.n);
if remove_mean
    total = window_sum(before, after, w);
end
energy = window_sum(before .^ 2, after .^ 2, w) - total .^ 2 ./ w.count;

% Not constant: the variance is above that of the rounding of the values
ref = repelem(ref, w.wlen);
varies = energy > w.count .* (eps * ref(w.half + (1 : w.n))) .^ 2;
end

function total = window_sum(before, after, w)
% Sum over the window of each sample, from the blocks before and after the limits
total = cumsum(after, 1);
total(1 : end - 1, :) = total(1 : end - 1, :) + cumsum(before(2 : end, :), 1, 'reverse');
total = total(w.half + (1 : w.n));
end
