function x_filtered = outlier_filter(x_raw, method, half_wlen, percentile)
% outlier_filter - Replace outlier samples by the mean or median of a sliding window around them.
%
%   For each channel, the threshold is the given percentile of the absolute
%   first differences |x(t+1) - x(t)| over the whole record, a robust scale
%   of the sample-to-sample variation of the signal. Each sample is compared
%   with the mean ('MEAN') or median ('MEDIAN') of the window of
%   2*half_wlen + 1 samples centered on it (truncated at the record edges);
%   when its absolute deviation from that local average reaches the
%   threshold, it is replaced by the local average. Other samples remain
%   unchanged. All decisions use the raw input (the replacements do not
%   feed back into later windows). The median is the robust choice for
%   isolated spikes; the mean spreads a spike into its window average.
%
%   Applications: outlier and spike removal, smoothing of heart-rate (RR)
%   time series, and preprocessing for QRS detection or baseline wander
%   removal.
%
% Syntax:
%   x_filtered = outlier_filter(x_raw, method, half_wlen, percentile)
%
% Inputs:
%   x_raw: Raw input signal, vector or matrix (channels x samples; any
%       amplitude unit). A vector in any orientation is one channel, and
%       the output has the orientation of the input.
%   method: Local average used as reference and replacement: 'MEAN' or
%       'MEDIAN' (required; any other value is an error).
%   half_wlen: Half length of the sliding window (samples); the window
%       spans t - half_wlen ... t + half_wlen.
%   percentile: Percentile (0-100) of the absolute first differences used
%       as the threshold; a higher percentile replaces fewer samples.
%
% Outputs:
%   x_filtered: Filtered signal, same size and units as x_raw.
%
% Example:
%   % Remove spurious beats from an RR-interval series (row vector, s)
%   rr_clean = outlier_filter(rr, 'MEDIAN', 5, 90);
%
% Revision History:
%   2023: First release.
%   2026: An unknown method is an error (it stopped on an undefined
%       variable).
%   2026: Python fixed to return a one-sample record unchanged, as here;
%       results unchanged here.
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels and
%       returned unchanged).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x_raw) && ~isscalar(x_raw);
if col_in, x_raw = x_raw.'; end

% Per-channel threshold: a percentile of the absolute first differences (sample-to-sample scale)
df = diff(x_raw, 1, 2);
diff_threshold = prctile(abs(df), percentile, 2);

T = size(x_raw, 2);

% Compare each sample with its local average and replace it when it deviates by the threshold or more
x_filtered = x_raw;
for t = 1 : T
    indexes = max(1, t - half_wlen) : min(T, t + half_wlen); % centered window, truncated at the edges
    switch method
        case 'MEAN'
            avg = mean(x_raw(:, indexes), 2);
        case 'MEDIAN'
            avg = median(x_raw(:, indexes), 2);
        otherwise
            error('Undefined method');
    end
    er = abs(x_raw(:, t) - avg);
    replace = er >= diff_threshold;
    x_filtered(replace, t) = avg(replace);
end
if col_in, x_filtered = x_filtered.'; end
