function HR = hr_from_peaks(peaks, fs, trim, method)
% hr_from_peaks - Average heart rate (beats per minute) from an R-peak impulse train.
%
%   The RR intervals are the sample distances between consecutive ones of the
%   impulse train. Their median, or their trimmed mean (the trim shortest and
%   the trim longest intervals removed), gives a robust average beat period
%   that a few missed or false R-peaks do not bias; the heart rate is
%   60*fs divided by that period. hr_calculation also detects the R-peaks.
%
% Syntax:
%   HR = hr_from_peaks(peaks, fs, trim, method)
%
% Inputs:
%   peaks: R-peak impulse train, a vector (row or column) with nonzero values
%       at the R-peaks, e.g. the first output of peak_det_local_search.
%   fs: Sampling frequency (Hz).
%   trim: Number of the shortest and of the longest RR intervals excluded
%       from the trimmed mean (used by 'trmean' only; any value for 'median').
%   method: 'median' (median RR interval) or 'trmean' (trimmed-mean RR interval).
%
% Outputs:
%   HR: Heart rate (beats per minute), 60*fs divided by the median or
%       trimmed-mean RR interval.
%
% Notes:
%   - Fewer than two R-peaks, or a trim that removes all intervals, give NaN.
%
% Example:
%   % R-peaks every 60/72 s (72 BPM) at fs = 500 Hz
%   fs = 500; peaks = zeros(1, 5000);
%   peaks(round((0.4 : 60/72 : 10)*fs)) = 1;
%   HR = hr_from_peaks(peaks, fs, 1, 'trmean')   % 72
%
% Revision History:
%   2009: First release
%   2026: Renamed from HRCalculationFromPeaks (snake_case);
%       HRCalculationFromPeaks remains as a deprecated wrapper.
%
% Authors:
%   Reza Sameni, 2009
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% RR intervals (samples) between consecutive R-peaks
D = diff(find(peaks));
if strcmp(method, 'median')
    HR = 60*fs/median(D);
elseif strcmp(method, 'trmean')
    % Drop the trim shortest and trim longest intervals (missed or false beats)
    D = sort(D);
    HR = 60*fs/mean(D(trim + 1 : end - trim));
else
    error('unknown method');
end
end
