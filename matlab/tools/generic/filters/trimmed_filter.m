function y = trimmed_filter(x, mode, wlen, varargin)
% trimmed_filter - Sliding-window mean, median, trimmed-mean, weighted-median
%   (L-filter), max and min filtering (pure MATLAB version of the C++/MEX
%   trimmed_filter in cpp/trimmed-mean-filter).
%
%   Order-statistics filters over a sliding window of wlen samples. Except
%   for the mean, each output sample is computed from the sorted window
%   s(1) <= ... <= s(wlen):
%     'median'   the middle sample (the mean of the two middle samples for
%                even wlen): rejects impulsive outliers and keeps edges;
%     'trmean'   the alpha-trimmed mean, the mean of s(alpha+1 : wlen-alpha):
%                discards the alpha smallest and largest samples, between
%                the mean (alpha = 0) and the median (alpha = (wlen-1)/2);
%     'wmedian'  the weighted sum of the order statistics
%                sum_k weights(k) s(k), k = alpha+1 ... wlen-alpha (an
%                L-filter; with weights summing to one it is a weighted
%                average of the sorted samples, not the weighted median
%                defined by sample repetition);
%     'max', 'min'  the local maximum and minimum (morphological dilation
%                and erosion with a flat window).
%   Typical uses on biosignals are robust baseline wander estimation and
%   impulsive-noise removal (e.g. a median or trimmed mean over a window
%   longer than the QRS complex for the ECG baseline).
%
% Syntax:
%   y = trimmed_filter(x, mode, wlen, alpha, weights)
%
% Inputs:
%   x: Input signal (vector; any amplitude unit).
%   mode: 'mean', 'median', 'trmean', 'wmedian', 'max' or 'min'.
%   wlen: Window length (samples, integer, 1 <= wlen <= length(x)).
%   alpha (optional): Number of sorted samples (a count) excluded at each end of the
%       window in 'trmean' and 'wmedian' modes (default 0; a non-negative
%       integer with 2*alpha < wlen, an error otherwise).
%   weights (optional): Weights of the sorted window samples ('wmedian'; a
%       vector of wlen values, any orientation, required in that mode;
%       weights(alpha+1 : wlen-alpha) are used).
%
% Outputs:
%   y: Filtered signal, same size and units as x.
%
% Method:
%   'mean' averages x over a window of wlen samples (shrinking at the
%   borders). The other modes sort the last wlen samples of the stream
%   [x(1)*ones(1, wlen), x, x(end)*ones(1, h)], h = floor((wlen-1)/2), at
%   sample n + h; i.e. the window is centered for odd wlen (one sample
%   earlier for even wlen) and padded with the first/last samples. Sums
%   are accumulated in sorted order, as in the C++ implementation. The
%   'max_index' and 'min_index' modes of the C++ version are not provided.
%   NaN samples sort last (after every number, the order of sort): for a
%   window that holds a NaN, 'max' is NaN, 'min' is the smallest number,
%   'median' is taken on the sorted window with the NaN at its upper end,
%   'trmean' and 'wmedian' are NaN unless alpha trims the NaN away, and
%   'mean' is NaN. The Python and C++ versions give the same values.
%
% Example:
%   y = trimmed_filter([5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7], 'trmean', 5, 2);
%   % ECG baseline (fs in Hz): trimmed mean over 0.6 s, discarding 20% of the samples at each end
%   wlen = round(0.6*fs); bl = trimmed_filter(ecg, 'trmean', wlen, round(0.2*wlen));
%
% References:
%   Gonzalo R. Arce (2004). Nonlinear Signal Processing: A Statistical
%   Approach. John Wiley & Sons Inc.
%
% Revision History:
%   2008: First release (C++)
%   2023: Renamed from deprecated version TrimmedFilter.cpp
%   2026: Pure MATLAB implementation (the MEX file is no longer shipped);
%       weights of either orientation; errors for 'wmedian' without
%       weights and for alpha >= wlen/2
%   2026-12-24: 'trmean' and 'wmedian' reject an alpha that is not a
%       non-negative integer (a negative alpha rescaled the output
%       silently); same in Python.
%   2026 (v5.1.0): NaN handling documented (NaN sorts last; the C++
%       filter now does the same).
%   2026 (v5.1.0): The error for a window longer than the input has an identifier
%       (trimmed_filter:windowTooLong).
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1}), alpha = varargin{1}; else, alpha = 0; end
if nargin > 4, weights = varargin{2}; else, weights = []; end
weights = weights(:)'; % row, as the sorted window (a column would expand the product to a matrix)
w = wlen;
n = numel(x);
if w < 1
    error('Window length must be greater than 0.');
end
if w > n
    error('trimmed_filter:windowTooLong', 'Window length exceeds the input vector length.');
end
y = zeros(size(x));
% Moving average: centered window [i - floor(w/2), i + floor((w+1)/2)) (0-based), truncated at the borders
if strcmp(mode, 'mean')
    for i = 0 : n - 1
        if i < floor(w/2)
            n1 = 0;
            if i < n - floor(w/2), n2 = i + floor((w+1)/2); else, n2 = n; end
        elseif i < n - floor(w/2)
            n1 = i - floor(w/2); n2 = i + floor((w+1)/2);
        else
            n1 = i - floor(w/2); n2 = n;
        end
        y(i + 1) = seqsum(x(n1 + 1 : n2)) / (n2 - n1);
    end
    return
end
if ~any(strcmp(mode, {'median', 'trmean', 'wmedian', 'max', 'min'}))
    error('Invalid mode. Available modes: ''mean'', ''median'', ''trmean'', ''wmedian'', ''max'', ''min''');
end
if any(strcmp(mode, {'trmean', 'wmedian'}))
    % alpha is a count of samples
    if ~isnumeric(alpha) || ~isscalar(alpha) || ~isfinite(alpha) || alpha < 0 || alpha ~= floor(alpha)
        error('alpha must be a non-negative integer (a count of samples).');
    end
    alpha = double(alpha);
    if 2 * alpha >= w
        error('alpha must be smaller than half the window length.');
    end
end
if strcmp(mode, 'wmedian') && numel(weights) < w - alpha
    error('The wmedian mode needs the weights of the sorted window samples (wlen values).');
end
% Order-statistics modes: the window ending h samples ahead of the current one, on a stream padded
% with w copies of the first sample and h copies of the last (as the C++ sorted list)
h = floor((w - 1) / 2);
stream = [x(1) * ones(1, w), x(:)', x(end) * ones(1, h)];
for i = 1 : n
    s = sort(stream(i + h + 1 : i + h + w));
    switch mode
        case 'median'
            if mod(w, 2) == 0
                y(i) = (s(w/2 + 1) + s(w/2)) / 2;
            else
                y(i) = s(floor(w/2) + 1);
            end
        case 'trmean'
            y(i) = seqsum(s(alpha + 1 : w - alpha)) / (w - 2 * alpha);
        case 'wmedian'
            y(i) = seqsum(weights(alpha + 1 : w - alpha) .* s(alpha + 1 : w - alpha));
        case 'max'
            y(i) = s(end);
        case 'min'
            y(i) = s(1);
    end
end
end

function t = seqsum(v)
% seqsum - Sequential (left-to-right) sum of v, in the order the C++ code
%   accumulates it, so the rounding matches the C++/MEX and Python versions
%   (sum() may add in a different order).
t = 0;
for k = 1 : numel(v)
    t = t + v(k);
end
end
