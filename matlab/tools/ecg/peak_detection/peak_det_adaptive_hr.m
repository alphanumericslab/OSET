function [peaks, peak_indexes] = peak_det_adaptive_hr(x, ff, fs, varargin)
% peak_det_adaptive_hr - R-peak detection by a sliding-window extremum search with a heart-rate adaptive width.
%
%   Detects R-peaks as the samples that are the largest (or smallest) value
%   within a window centered on them, in two rounds:
%
%   1. A fixed half window of th beat periods, rng = floor(th*fs/ff)
%      samples, computed from the approximate beat rate ff. Every sample
%      that is the extremum of x over j-rng : j+rng is a candidate peak.
%   2. The RR intervals between the first-round peaks are smoothed (a
%      3-sample moving median followed by a 3-sample moving mean, which
%      removes isolated missed or extra beats), converted to a local rate in
%      beats per sample and linearly interpolated over all samples. The
%      search is repeated with a half window of th2 local beat periods, so
%      that the window follows heart-rate changes along the record.
%
%   Finally, peaks whose absolute amplitude is below rejection_threshold
%   times the absolute median peak amplitude are rejected as T-waves or noise
%   spikes. Near the record edges, where a centered window does not fit, the
%   extremum is searched over the first 2*rng or the last 2*rng + 1 samples
%   (clipped to the record). With the defaults (th = 0.5, th2 = 0.8) two
%   detected peaks are at least about 0.8 RR intervals apart.
%
% Syntax:
%   [peaks, peak_indexes] = peak_det_adaptive_hr(x, ff, fs)
%   [peaks, peak_indexes] = peak_det_adaptive_hr(x, ff, fs, flag, [th, th2], rejection_threshold)
%
% Inputs:
%   x: ECG signal, vector (row or column) of length N, baseline wander removed
%       (any amplitude unit: the thresholds are relative).
%   ff: approximate heart rate in Hz (beats per second, e.g. 1.2 for 72 bpm).
%   fs: sampling frequency in Hz (any positive real value).
%   flag (optional): 1 to detect positive peaks, 0 for negative peaks. Default
%       (or []): positive if abs(max(x)) > abs(min(x)), negative otherwise.
%   [th, th2] (optional): half-window widths of the first and second rounds,
%       as fractions of the beat period (default [0.5, 0.8]).
%   rejection_threshold (optional): peaks with abs(x) below this fraction of
%       the absolute median peak amplitude are removed (default 0.3).
%
% Outputs:
%   peaks: binary impulse train of the detected R-peaks, 1 x N row vector.
%   peak_indexes: sample indexes (1-based) of the detected R-peaks, row vector.
%
% Notes:
%   - Remove the baseline wander before detection; the extremum search and the
%     amplitude rejection assume a zero-mean baseline.
%   - If the first round finds fewer than two peaks (no RR interval), the
%     second round uses the given rate ff over the whole record.
%   - The half windows are floored with a 1e-9 tolerance so that a width that
%     is exactly an integer number of samples is not decided by rounding.
%   - A sample is a peak if it equals the window extremum, so a flat
%     (saturated) top can give several adjacent peaks.
%
% Example:
%   % R-peaks of a baseline-corrected ECG sampled at 1 kHz, heart rate ~1.2 Hz
%   [peaks, idx] = peak_det_adaptive_hr(ecg, 1.2, 1000);
%   plot(ecg); hold on; plot(idx, ecg(idx), 'ro');
%
% Revision History:
%   2021: First release.
%   2023: Renamed from deprecated version PeakDetectionAdaptiveHR.
%   2026: Custom thresholds [th, th2] are read correctly (they raised an
%       error); the edge search windows are clipped to the signal length
%       (short signals gave an index error); the half windows are computed
%       from the rate in beats per sample with a 1e-9 flooring tolerance
%       (MATLAB and Python differed by one peak at fs = 1000.3 Hz); fewer than
%       two first-round peaks fall back to the given rate ff (was an index
%       error).
%
% Authors:
%   Reza Sameni, 2021-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

N = length(x);
peaks0 = zeros(1, N);
peaks = zeros(1, N);

% Optional inputs; the default polarity follows the dominant extremum of x
if nargin > 3 && ~isempty(varargin{1})
    flag = varargin{1};
else
    flag = abs(max(x)) > abs(min(x));
end

if nargin > 4 && ~isempty(varargin{2})
    thresholds = varargin{2};
    th = thresholds(1);
    th2 = thresholds(2);
else
    th = 0.5;
    th2 = 0.8;
end

if nargin > 5 && ~isempty(varargin{3})
    rejection_threshold = varargin{3};
else
    rejection_threshold = 0.3; % rejects peaks below 30% of the median peak amplitude
end

rng = floor(th * fs / ff + 1e-9); % half window: th beats, in samples (tolerance: an exact integer is not decided by rounding)

% First round: a sample is a peak if it is the extremum of a window of +-rng
% samples centered on it; near the edges, the first or last 2*rng samples are
% searched instead (clipped to the record)
if flag
    for j = 1 : N
        if j > rng && j < N - rng
            index = j - rng : j + rng;
        elseif j > rng
            index = max(1, N - 2 * rng) : N;
        else
            index = 1 : min(N, 2 * rng);
        end
        
        if max(x(index)) == x(j)
            peaks0(j) = 1;
        end
    end
else
    for j = 1 : N
        if j > rng && j < N - rng
            index = j - rng : j + rng;
        elseif j > rng
            index = max(1, N - 2 * rng) : N;
        else
            index = 1 : min(N, 2 * rng);
        end
        
        if min(x(index)) == x(j)
            peaks0(j) = 1;
        end
    end
end

% Local heart rate from the first-round peaks: the RR intervals are smoothed
% by a 3-sample median (isolated missed or extra beats) and a 3-sample mean
II = find(peaks0);
if length(II) < 2 % no RR interval: use the given heart rate
    r_interpolated = (ff / fs) * ones(1, N);
else
    RR_intervals = diff(II); % in samples
    RR_intervals_smoothed = baseline_sliding_window(RR_intervals, 3, 'md');
    RR_intervals_smoothed2 = baseline_sliding_window(RR_intervals_smoothed, 3, 'mn');
    r = 1 ./ [RR_intervals_smoothed2(1), RR_intervals_smoothed2]; % local rate (beats per sample) at the peaks II
    % Extend the rate to the first and last samples, so that it can be
    % interpolated over the whole record
    if II(1) > 1
        II = [1, II];
        r = [mean(r(1:2)), r];
    end
    if II(end) < N
        II = [II, N];
        r = [r, mean(r(end-1:end))];
    end
    r_interpolated = interp1(II, r, 1:N); % 1 x N
end
rng2 = floor(th2 ./ r_interpolated + 1e-9); % half window: th2 local beats, in samples

% Second round: same extremum search with the local, rate-adaptive half window
if flag
    for j = 1 : N
        if j > rng2(j) && j < N - rng2(j)
            index = j - rng2(j) : j + rng2(j);
        elseif j > rng2(j)
            index = max(1, N - 2 * rng2(j)) : N;
        else
            index = 1 : min(N, 2 * rng2(j));
        end
        
        if max(x(index)) == x(j)
            peaks(j) = 1;
        end
    end
else
    for j = 1 : N
        if j > rng2(j) && j < N - rng2(j)
            index = j - rng2(j) : j + rng2(j);
        elseif j > rng2(j)
            index = max(1, N - 2 * rng2(j)) : N;
        else
            index = 1 : min(N, 2 * rng2(j));
        end
        
        if min(x(index)) == x(j)
            peaks(j) = 1;
        end
    end
end

% Reject low-amplitude peaks (T-waves, noise spikes) relative to the median
% R-peak amplitude
I = find(peaks);
peak_amps = median(x(I));
J = abs(x(I)) < rejection_threshold * abs(peak_amps);
peaks(I(J)) = 0;

peak_indexes = find(peaks);
