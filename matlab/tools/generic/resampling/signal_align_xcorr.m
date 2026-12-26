function [x_aligned, y_aligned, lag, corr] = signal_align_xcorr(x, y, max_lag, min_overlap, fill_value)
% signal_align_xcorr - Align two signals on a common time axis, at the lag of their largest correlation coefficient.
%
%   Two recordings of the same activity that were started at different
%   instants (two devices, two files) are shifted relative to each other by
%   an unknown number of samples. For every lag from -max_lag to max_lag the
%   correlation coefficient of the overlapping samples of x(n) and
%   y(n + lag) is computed; the lag of the largest coefficient is selected.
%   Unlike the peak of the raw cross-correlation, the coefficient is
%   normalized over the overlap, so it does not favor the small lags (long
%   overlaps) and does not depend on the gains and offsets of the signals.
%   The signal that starts later is then padded at its beginning, and the
%   shorter one at its end.
%
% Syntax:
%   [x_aligned, y_aligned, lag, corr] = signal_align_xcorr(x, y, max_lag)
%   [x_aligned, y_aligned, lag, corr] = signal_align_xcorr(x, y, max_lag, min_overlap, fill_value)
%
% Inputs:
%   x, y: Signals (vectors, any orientation, possibly of different lengths;
%       any units), sampled at the same frequency, without NaN.
%   max_lag: Largest lag searched in each direction (samples), >= 0.
%   min_overlap (optional): Smallest number of overlapping samples for a
%       lag to be considered, >= 2. Default ([]): half the length of the
%       shorter signal, which avoids the chance correlations of short
%       overlaps.
%   fill_value (optional): Value of the padded samples. Default NaN.
%
% Outputs:
%   x_aligned, y_aligned: Aligned signals (row vectors of equal lengths;
%       units of x and y): x_aligned(n) and y_aligned(n) are simultaneous.
%   lag: Delay of y relative to x (samples): x(n) matches y(n + lag).
%       Positive when y starts earlier (the event seen at x(n) is seen lag
%       samples later in y).
%   corr: Correlation coefficient of the overlapping samples at this lag
%       (unitless, -1 to 1).
%
% Notes:
%   - The correlation is signed: for a signal of inverted polarity, align x
%     with -y. Among equal correlations the most negative lag is selected.
%     The lag has a resolution of one sample and is constant over the
%     record; sliding_lag_correlation follows a lag that drifts.
%   - Errors: 'signal_align_xcorr:input' (x or y empty or with NaN),
%     'signal_align_xcorr:max_lag', 'signal_align_xcorr:min_overlap',
%     'signal_align_xcorr:overlap' (no lag in the range has min_overlap
%     overlapping samples on which both signals vary).
%   - The Python signal_align_xcorr gives the same results (as 1-D arrays).
%
% Example:
%   z = sin((0 : 199).^1.5 / 40);
%   [xa, ya, lag, corr] = signal_align_xcorr(z(31 : 180), 2 * z(1 : 150) + 1, 50);
%   lag   % 30
%
% Revision History:
%   2025: First release.
%   2026 (v5.1.0): First version in OSET: the signal that starts later is
%       padded at its beginning (the other one was padded, which doubled
%       the misalignment); correlation coefficient of the overlapping
%       samples at each lag; signals of different lengths.
%
% Authors:
%   Reza Sameni, 2025-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4, min_overlap = []; end
if nargin < 5 || isempty(fill_value), fill_value = NaN; end
x = double(x(:)');
y = double(y(:)');
if isempty(x) || isempty(y) || any(isnan(x)) || any(isnan(y))
    error('signal_align_xcorr:input', 'x and y should be non-empty vectors without NaN.');
end
is_integer = @(v) isnumeric(v) && isscalar(v) && isreal(v) && v == round(v);
if ~is_integer(max_lag) || max_lag < 0
    error('signal_align_xcorr:max_lag', 'max_lag should be a nonnegative integer (samples).');
end
if isempty(min_overlap)
    min_overlap = max(2, floor(min(numel(x), numel(y)) / 2));
elseif ~is_integer(min_overlap) || min_overlap < 2
    error('signal_align_xcorr:min_overlap', 'min_overlap should be an integer >= 2 (samples).');
end
max_lag = double(max_lag);

best = [];
corr = -Inf;
for lag = -max_lag : max_lag
    % Overlapping samples of x(n) and y(n + lag)
    n = min(numel(x) - max(0, -lag), numel(y) - max(0, lag));
    if n < min_overlap
        continue
    end
    xs = x(max(0, -lag) + (1 : n));
    ys = y(max(0, lag) + (1 : n));

    % Correlation coefficient over the overlap, so short and long overlaps are comparable
    xs = xs - mean(xs);
    ys = ys - mean(ys);
    den = sqrt(sum(xs.^2) * sum(ys.^2));
    if ~(den > 0)
        continue % a constant segment has no correlation
    end
    r = sum(xs .* ys) / den;
    if r > corr
        best = lag;
        corr = r;
    end
end
if isempty(best)
    error('signal_align_xcorr:overlap', 'No lag in the range has enough overlapping samples on which both signals vary.');
end
lag = best;

% x(n) matches y(n + lag): a delayed y (lag > 0) is aligned by shifting x to the right
front_x = max(0, lag);
front_y = max(0, -lag);
total = max(numel(x) + front_x, numel(y) + front_y);
x_aligned = repmat(double(fill_value), 1, total);
y_aligned = x_aligned;
x_aligned(front_x + (1 : numel(x))) = x;
y_aligned(front_y + (1 : numel(y))) = y;
corr = min(max(corr, -1), 1);
end
