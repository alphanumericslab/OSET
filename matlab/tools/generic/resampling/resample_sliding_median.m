function [y, ty, count] = resample_sliding_median(x, tx, dt, wlen)
% resample_sliding_median - Resample an irregularly sampled signal on a uniform time grid, by the median of the samples in a sliding time window.
%
%   Each output sample is the median of the input samples whose times are
%   within wlen / 2 of the output time. The median rejects isolated outliers
%   (a misdetected beat in a heart-rate series, a spurious reading), and,
%   unlike an interpolation, a gap longer than the window stays empty (NaN)
%   instead of being bridged. It suits slowly varying series that are
%   sampled at irregular instants and more densely than the output grid:
%   beat-to-beat heart rate, breath-to-breath measures, blood pressure
%   readings.
%
% Syntax:
%   [y, ty, count] = resample_sliding_median(x, tx, dt, wlen)
%
% Inputs:
%   x: Signal samples (vector, any orientation; any units). NaN samples are
%       ignored.
%   tx: Sample times (vector, same length as x; s or any time unit), in any
%       order, without NaN.
%   dt: Interval of the output grid (units of tx), > 0.
%   wlen: Length of the window (units of tx), > 0. A window shorter than dt
%       leaves the samples between two windows unused.
%
% Outputs:
%   y: Resampled signal (row vector; units of x); NaN where the window
%       holds no sample.
%   ty: Output times (row vector; units of tx): min(tx), min(tx) + dt, ...
%       up to max(tx).
%   count: Number of samples in the window of each output sample (row
%       vector).
%
% Notes:
%   - The window is closed: samples at exactly wlen / 2 from the output
%     time are included. With an even number of samples in the window the
%     median is the mean of the two middle ones.
%   - Errors: 'resample_sliding_median:size' (x and tx empty or of
%     different lengths), 'resample_sliding_median:tx' (NaN or Inf),
%     'resample_sliding_median:window' (dt or wlen not positive).
%   - The Python resample_sliding_median gives the same results (as 1-D
%     arrays).
%
% Example:
%   [y, ty, count] = resample_sliding_median([1 2 50 3 4], [0 0.4 0.5 0.6 2], 1, 1.5)
%   % y = [2.5 3 4], ty = [0 1 2], count = [4 3 1]
%
% Revision History:
%   2025: First release.
%   2026 (v5.1.0): First version in OSET: unsorted and repeated sample
%       times accepted; the number of samples of each window is an output.
%
% Authors:
%   Reza Sameni, 2025-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = double(x(:)');
tx = double(tx(:)');
if numel(x) ~= numel(tx) || isempty(x)
    error('resample_sliding_median:size', 'x and tx should be non-empty vectors of the same length.');
end
if ~all(isfinite(tx))
    error('resample_sliding_median:tx', 'tx should not contain NaN or Inf.');
end
if ~(dt > 0) || ~(wlen > 0)
    error('resample_sliding_median:window', 'dt and wlen should be positive.');
end

% Uniform output grid over the span of the sample times; the tolerance keeps the last grid
% point when the span is a multiple of dt up to rounding
t_first = min(tx);
t_last = max(tx);
ty = t_first + dt * (0 : floor((t_last - t_first) / dt * (1 + 4 * eps)));

% Valid samples in the order of their times
keep = ~isnan(x);
x = x(keep);
tx = tx(keep);
[tx, order] = sort(tx); % stable
x = x(order);

% Samples in the window of each output time: both ends of the window move forward only
y = nan(1, numel(ty));
count = zeros(1, numel(ty));
first = 1;
stop = 1;
for i = 1 : numel(ty)
    lo = ty(i) - wlen / 2;
    hi = ty(i) + wlen / 2;
    while first <= numel(tx) && tx(first) < lo
        first = first + 1;
    end
    stop = max(stop, first);
    while stop <= numel(tx) && tx(stop) <= hi
        stop = stop + 1;
    end
    count(i) = stop - first;
    if count(i) > 0
        y(i) = median(x(first : stop - 1));
    end
end
end
