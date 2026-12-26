function features = eda_features(eda, fs, f_smooth, f_peaks)
% eda_features - Rising and falling segment features of an electrodermal activity (EDA) signal.
%
%   A skin conductance response is a fast rise of the conductance followed
%   by a slow recovery. The EDA is smoothed (zero-phase lowpass at f_smooth)
%   and divided at its local maxima and minima, found in a sliding window of
%   1/f_peaks seconds (peak_det_simple). Each rising segment (from a trough
%   to the next peak) and each falling segment (from a peak to the next
%   trough) is described by its level change, its duration, and the mean and
%   the median of the smoothed EDA over it. The features are returned per
%   segment and as time series of the length of the signal: the value of a
%   segment is held over its samples, the samples between the segments are
%   interpolated linearly (the first and last values are held at the ends)
%   and the series is smoothed with the same lowpass filter.
%
% Syntax:
%   features = eda_features(eda, fs, f_smooth)
%   features = eda_features(eda, fs, f_smooth, f_peaks)
%
% Inputs:
%   eda: EDA signal (skin conductance), a row or column vector, in uS (or
%       any unit: the amplitude outputs are in the unit of eda), without
%       NaN.
%   fs: Sampling frequency in Hz (any positive real value).
%   f_smooth: Cut-off frequency in Hz of the smoothing of the EDA and of
%       the feature series, below fs/2. A response lasts seconds, so about
%       1 Hz removes the measurement noise only.
%   f_peaks (optional): Maximum rate of the responses in Hz: one maximum
%       and one minimum are kept per window of 1/f_peaks seconds. Default
%       1.0. [] takes the default.
%
% Outputs:
%   features: Structure with the fields
%       eda_lp: the smoothed EDA (1 x N row vector);
%       rise_amp, rise_width, rise_avg, rise_median, fall_amp, fall_width,
%           fall_avg, fall_median: time series of the length of eda (1 x N;
%           amp: absolute level change, avg and median in the unit of eda;
%           width in s), all NaN when the record has no segment of that
%           kind;
%       peak_indexes, nadir_indexes: sample indexes (1-based) of the maxima
%           and minima (row vectors);
%       rise_segments, fall_segments: structures with the per-segment
%           values onset and offset (sample indexes, 1-based), amp, width,
%           avg and median (row vectors, one element per segment).
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Notes:
%   - The segments describe the signal as it is, tonic level included: no
%     decomposition into tonic and phasic components is made, and a slow
%     drift is measured as a long segment. Extrema at the first and last
%     samples of the record are not used.
%   - Errors (identifier eda_features:<tag>): eda is not a vector of at
%     least 3 samples (input) or has NaN (nan), fs (fs), f_smooth
%     (f_smooth) or f_peaks (f_peaks) out of range.
%
% Example:
%   % Responses of 1 uS with a 2 s rise and an 8 s recovery
%   fs = 50; t = (0 : 1/fs : 100 - 1/fs);
%   eda = 5 + interp1([0 2 10], [0 1 0], mod(t, 10));
%   f = eda_features(eda, fs, 5);
%   median(f.rise_segments.width)   % about 2 s
%
% References:
%   Boucsein W. Electrodermal Activity (2nd ed.). New York, NY: Springer,
%       2012, doi:10.1007/978-1-4614-1126-0 (amplitude, rise time and
%       recovery of the skin conductance response).
%
% Revision History:
%   2024: First release (script that also wrote the features to a file)
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the file
%       output is dropped; a segment starts at the last extremum before its
%       end (two successive troughs without a peak between them gave
%       overlapping segments); the unfinished segment at the end of the
%       record is not measured (its duration was that of the truncated
%       part); the features are measured on the smoothed signal; the
%       feature series are held, not extrapolated, outside the first and
%       last segments; the segments are returned as a table.
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(f_peaks)
    f_peaks = 1.0;
end
if ~isnumeric(eda) || ~isvector(eda) || numel(eda) < 3
    error('eda_features:input', 'eda must be a vector of at least 3 samples');
end
eda = double(eda(:)');
if ~all(isfinite(eda))
    error('eda_features:nan', 'eda must not contain NaN or infinite samples');
end
if ~(isscalar(fs) && isfinite(fs) && fs > 0)
    error('eda_features:fs', 'fs must be a positive finite sampling frequency (Hz)');
end
if ~(isscalar(f_smooth) && f_smooth > 0 && f_smooth < fs/2)
    error('eda_features:f_smooth', 'f_smooth must be between 0 and fs/2 (Hz)');
end
if ~(isscalar(f_peaks) && f_peaks > 0 && f_peaks < fs/2)
    error('eda_features:f_peaks', 'f_peaks must be between 0 and fs/2 (Hz)');
end

% Smooth before the extremum search: a response lasts seconds, faster changes are noise
lp = lp_filter_zero_phase(eda, f_smooth/fs);
n = numel(lp);

% One extremum per window: a flat segment would otherwise be a run of extrema.
% The first and last samples are extrema of their windows without being turning points.
[~, peaks] = peak_det_simple(lp, f_peaks/fs, 1, true);
peaks = peaks(:)';
peaks = peaks(peaks > 1 & peaks < n);
[~, nadirs] = peak_det_simple(lp, f_peaks/fs, 0, true);
nadirs = nadirs(:)';
nadirs = nadirs(nadirs > 1 & nadirs < n);
features = struct('eda_lp', lp, 'peak_indexes', peaks, 'nadir_indexes', nadirs);

% A rise runs from a trough to the next peak, a recovery from a peak to the next trough
kinds = {'rise', nadirs, peaks; 'fall', peaks, nadirs};
keys = {'amp', 'width', 'avg', 'median'};
for m = 1 : 2
    [bounds, values] = segments(lp, fs, kinds{m, 2}, kinds{m, 3});
    table = struct('onset', bounds(1, :), 'offset', bounds(2, :));
    for k = 1 : 4
        table.(keys{k}) = values(k, :);

        % Piecewise constant over the segments, made continuous by interpolation and smoothing
        series = nan(1, n);
        for s = 1 : size(bounds, 2)
            series(bounds(1, s) : bounds(2, s)) = values(k, s);
        end
        known = find(~isnan(series));
        if ~isempty(known)
            if isscalar(known)
                series(:) = series(known);
            else
                series = interp1(known, series(known), 1 : n, 'linear');
                series(1 : known(1)) = series(known(1));       % the end values are held
                series(known(end) : n) = series(known(end));
            end
            series = lp_filter_zero_phase(series, f_smooth/fs);
        end
        features.([kinds{m, 1} '_' keys{k}]) = series;
    end
    features.([kinds{m, 1} '_segments']) = table;
end
end

function [bounds, values] = segments(x, fs, onsets, offsets)
% First and last samples of the segments (2 x segments) and their four features (4 x segments)
bounds = zeros(2, 0);
values = zeros(4, 0);
previous = 0;
for b = offsets
    % The segment starts at the last onset after the previous offset: the extremum it leaves
    a = onsets(onsets > previous & onsets < b);
    previous = b;
    if isempty(a)
        continue
    end
    a = a(end);
    s = x(a : b);
    bounds(:, end + 1) = [a; b]; %#ok<AGROW>
    values(:, end + 1) = [abs(x(b) - x(a)); (b - a)/fs; mean(s); median(s)]; %#ok<AGROW>
end
end
