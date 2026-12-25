function [peaks, props] = scipy_find_peaks(x, height, distance)
% scipy_find_peaks - Local maxima of a signal with scipy.signal.find_peaks semantics (height, distance).
%
%   Finds the local maxima of a 1-D signal as scipy.signal.find_peaks does:
%   a sample (or a flat plateau) higher than both neighbours, a plateau
%   reported at its middle sample (the lower middle for an even width; on
%   0-based indexes, as scipy), the first and last samples never peaks.
%   The peaks are then kept by height (height(1) <= x <= height(2)) and by
%   distance: starting from the highest peak, the peaks closer than
%   ceil(distance) samples to a kept one are removed. MATLAB's findpeaks
%   differs (plateaus, ties, MinPeakDistance), so its peaks may differ.
%   Peaks of exactly equal height are processed in the order of a stable
%   sort; numpy's argsort (quicksort) may order such ties otherwise.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   peaks = scipy_find_peaks(x)
%   peaks = scipy_find_peaks(x, height)
%   [peaks, props] = scipy_find_peaks(x, height, distance)
%
% Inputs:
%   x: Real vector (any orientation). Any amplitude unit.
%   height (optional): Minimum height, or [min max] ([] or NaN for an open
%       bound), in the units of x. Default [] (no condition).
%   distance (optional): Minimum distance between peaks in samples (>= 1).
%       Default [] (no condition).
%
% Outputs:
%   peaks: Row vector of 1-based peak indexes (scipy's 0-based index + 1),
%       increasing.
%   props: Struct; field peak_heights (row, x at the peaks, units of x) when height is
%       given, as scipy's properties dict.
%
% Example:
%   % R-peak candidates of an ECG at 500 Hz: above 0.5 and at least 0.25 s apart
%   fs = 500; ecg = randn(1, 5000);
%   r = scipy_find_peaks(ecg, 0.5, round(0.25 * fs));
%
% References:
%   scipy.signal.find_peaks: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.find_peaks.html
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

if nargin < 2, height = []; end
if nargin < 3, distance = []; end
if ~(isnumeric(x) || islogical(x)) || ~isreal(x) || ~(isvector(x) || isempty(x))
    error('scipy_find_peaks:x', '`x` must be a 1-D real array');
end
if ~isempty(distance) && ~(isscalar(distance) && distance >= 1)
    error('scipy_find_peaks:distance', '`distance` must be greater or equal to 1');
end
x = double(x(:).');
n = numel(x);
% Local maxima (scipy _local_maxima_1d). The loop keeps scipy's 0-based i,
% so x(i + 1) is scipy's x[i]: after a rise, scan the plateau ahead and
% keep its middle if the signal then falls.
mid = zeros(1, 0);
i = 1;
i_max = n - 1;
while i < i_max
    if x(i) < x(i + 1)                      % x[i-1] < x[i]
        i_ahead = i + 1;
        while i_ahead < i_max && x(i_ahead + 1) == x(i + 1)
            i_ahead = i_ahead + 1;
        end
        if x(i_ahead + 1) < x(i + 1)
            mid(end + 1) = floor((i + i_ahead - 1) / 2); %#ok<AGROW>
            i = i_ahead;
        end
    end
    i = i + 1;
end
peaks = mid + 1;                            % 1-based
props = struct();
% Height condition (scipy _select_by_property).
if ~isempty(height)
    if isscalar(height)
        hmin = height; hmax = NaN;
    elseif numel(height) == 2
        hmin = height(1); hmax = height(2);
    else
        error('scipy_find_peaks:height', 'height must be a scalar or [min max]');
    end
    h = x(peaks);
    keep = true(size(peaks));
    if ~isnan(hmin), keep = keep & (hmin <= h); end
    if ~isnan(hmax), keep = keep & (h <= hmax); end
    peaks = peaks(keep);
    props.peak_heights = h(keep);
end
% Distance condition, applied after the height condition (as scipy).
if ~isempty(distance)
    keep = select_by_distance(peaks, x(peaks), distance);
    peaks = peaks(keep);
    if isfield(props, 'peak_heights')
        props.peak_heights = props.peak_heights(keep);
    end
end
end

function keep = select_by_distance(peaks, priority, distance)
% select_by_distance - Peaks kept by the minimum-distance rule (scipy
% _select_by_peak_distance). The peaks are visited from the highest
% priority (height) down; each one still kept removes its neighbours, on
% both sides, that are closer than ceil(distance) samples. peaks must be
% increasing; keep is a logical row of the size of peaks.
np_ = numel(peaks);
keep = true(1, np_);
d = ceil(distance);
[~, order] = sort(priority, 'ascend');
for ii = np_ : -1 : 1
    j = order(ii);
    if ~keep(j)
        continue
    end
    k = j - 1;
    while k >= 1 && peaks(j) - peaks(k) < d
        keep(k) = false;
        k = k - 1;
    end
    k = j + 1;
    while k <= np_ && peaks(k) - peaks(j) < d
        keep(k) = false;
        k = k + 1;
    end
end
end
