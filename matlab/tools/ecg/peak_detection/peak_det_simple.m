function [peaks, peak_indexes] = peak_det_simple(x, ff, flag, varargin)
% peak_det_simple - R-peak detection by a fixed-width sliding-window extremum search.
%
%   Marks as a peak every sample that is the maximum (or minimum) of x
%   within a window centered on it. The half window is half the expected beat
%   period, rng = floor(0.5/ff) samples (a whole number up to round-off is
%   kept: ff = 1/186 gives 93), so the window spans about one beat
%   and only the dominant extremum of each beat (normally the R-wave) is
%   kept. Near the record edges, where a centered window does not fit, the
%   extremum is searched over the first 2*rng or the last 2*rng + 1 samples
%   (clipped to the record). A window that is identically zero gives no
%   peak. Both the maxima and the minima are found; flag selects which train
%   is returned, or selects it automatically as the polarity whose extrema
%   have the larger absolute median amplitude.
%
% Syntax:
%   [peaks, peak_indexes] = peak_det_simple(x, ff, flag)
%   [peaks, peak_indexes] = peak_det_simple(x, ff, flag, omit_close_peaks)
%
% Inputs:
%   x: ECG signal, vector (row or column) of length N, baseline wander
%       removed (any amplitude unit: the thresholds are relative).
%   ff: approximate heart rate normalized by the sampling frequency, i.e.
%       ff = HR/fs with HR in Hz (beats per sample, e.g. 1.2/1000).
%   flag: 1 to detect positive peaks, 0 for negative peaks (nadirs), 2 to
%       select the polarity whose extrema have the larger absolute median
%       amplitude.
%   omit_close_peaks (optional): true/1 to remove, from each pair of
%       successive peaks closer than rng samples, the earlier one; false/0
%       (default) keeps all peaks.
%
% Outputs:
%   peaks: binary impulse train of the detected R-peaks, 1 x N row vector.
%   peak_indexes: sample indexes (1-based) of the detected R-peaks, row vector.
%
% Notes:
%   - Two peaks closer than rng samples cannot both be the maximum of their
%     windows (unless equal), so beats faster than about twice the expected
%     rate are missed. For beat periods much longer than 1/ff, secondary
%     extrema between beats (e.g. large T-waves) may also be detected.
%   - A sample is a peak if it equals the window extremum, so a flat
%     (saturated) top can give several adjacent peaks.
%   - Remove the baseline wander before detection.
%
% Example:
%   % R-peaks of a baseline-corrected ECG sampled at 1 kHz, heart rate ~1.2 Hz
%   [peaks, idx] = peak_det_simple(ecg, 1.2/1000, 1);
%   plot(ecg); hold on; plot(idx, ecg(idx), 'ro');
%
% Revision History:
%   2006: First release
%   2023: Replaced deprecated version PeakDetection
%   2023: Added mode = 2 to automatically detect sign
%   2023: A window that is identically zero gives no peak (avoids trivial
%         all-zero peaks)
%   2026: The edge search windows are clipped to the signal length (signals
%         shorter than 2*floor(0.5/ff) + 1 samples gave an index error)
%   2026 (v5.1.0): The half window floor(0.5/ff) was one sample short when
%         0.5/ff is a whole number up to round-off (e.g. ff = 1/186 gave 92
%         instead of 93, about 3 % of the rates 1/w); it is now
%         floor(0.5/ff + 1e-9), as in peak_det_adaptive_hr.
%
% Authors:
%   Reza Sameni, Davood Fattahi, 2006-2023
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Set default values for optional arguments
if nargin > 3 && ~isempty(varargin{1})
    omit_close_peaks = varargin{1};
else
    omit_close_peaks = 0;
end

N = length(x);

% Half window: half the expected beat period, in samples
% (the tolerance keeps a value that is a whole number up to round-off, e.g. 0.5/(1/186))
rng = floor(0.5 / ff + 1e-9);

% Maxima: samples equal to the largest value of a window centered on them;
% near the edges the window is shifted inside the record
peaks = zeros(1, N);
for j = 1 : N
    if j > rng && j < N - rng
        index = (j - rng) : (j + rng);
    elseif j > rng
        index = max(1, N - 2 * rng) : N;
    else
        index = 1 : min(N, 2 * rng);
    end

    if max(x(index)) == x(j) && any(x(index)) % an all-zero window gives no peak
        peaks(j) = 1;
    end
end

% Minima (nadirs), with the same windows
nadirs = zeros(1, N);
for j = 1 : N
    if j > rng && j < N - rng
        index = (j - rng) : (j + rng);
    elseif j > rng
        index = max(1, N - 2 * rng) : N;
    else
        index = 1 : min(N, 2 * rng);
    end

    if min(x(index)) == x(j) && any(x(index)) % an all-zero window gives no peak
        nadirs(j) = 1;
    end
end

% Polarity of the returned train
switch flag
    case 1
        % Positive peaks: the maxima are kept
    case 0
        % Negative peaks explicitly requested
        peaks = nadirs; 
    case 2
        % Automatic: the polarity whose extrema have the larger absolute
        % median amplitude is taken as the R-wave polarity
        if abs(median(x(logical(peaks)))) < abs(median(x(logical(nadirs))))
            peaks = nadirs;
        end
end

% Optionally remove the earlier peak of each pair closer than rng samples
if omit_close_peaks
    I = find(peaks);
    d = diff(I);
    peaks(I(d < rng)) = 0;
end
peak_indexes = find(peaks);
