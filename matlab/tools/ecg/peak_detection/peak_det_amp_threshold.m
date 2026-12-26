function [peaks, peak_indexes] = peak_det_amp_threshold(x, ff, th, varargin)
% peak_det_amp_threshold - R-peak detection by sliding-window extremum search and amplitude thresholding.
%
%   Two-step detector. Candidate peaks are first found with peak_det_simple:
%   every sample that is the extremum of x within a window of about one
%   expected beat period (half window floor(0.5/ff) samples) is a candidate.
%   Candidates whose absolute amplitude is below th times a reference
%   amplitude are then rejected as T-waves, P-waves or noise. The reference
%   is the maximum, median or mean of the absolute candidate amplitudes
%   (level). The median and mean references are less sensitive than the
%   maximum to a single large artifact.
%
% Syntax:
%   [peaks, peak_indexes] = peak_det_amp_threshold(x, ff, th)
%   [peaks, peak_indexes] = peak_det_amp_threshold(x, ff, th, flag, level)
%
% Inputs:
%   x: ECG signal, vector (row or column) of length N, baseline wander
%       removed (any amplitude unit: the thresholds are relative).
%   ff: approximate heart rate normalized by the sampling frequency, i.e.
%       ff = HR/fs with HR in Hz (beats per sample, e.g. 1.2/1000).
%   th: rejection threshold, a fraction of the reference amplitude
%       (unitless, e.g. 0.3); candidates with abs(x) < th * reference are removed.
%   flag (optional): 1 to detect positive peaks, 0 for negative peaks.
%       Default (or []): positive if abs(max(x)) > abs(min(x)), negative
%       otherwise.
%   level (optional): reference amplitude of the absolute candidate peaks,
%       'MAX' (default), 'MEDIAN' or 'MEAN'.
%
% Outputs:
%   peaks: binary impulse train of the detected R-peaks, 1 x N row vector.
%   peak_indexes: sample indexes (1-based) of the detected R-peaks, row vector.
%
% Notes:
%   - Two peaks closer than floor(0.5/ff) samples cannot both be detected,
%     so beats faster than about twice the expected rate are missed; for
%     beat periods much longer than 1/ff, secondary extrema between beats
%     may become candidates, which the amplitude threshold is meant to
%     reject.
%   - Remove the baseline wander before detection; the amplitude test
%     assumes a zero baseline.
%
% Example:
%   % R-peaks of a baseline-corrected ECG sampled at 1 kHz, heart rate ~1.2 Hz;
%   % peaks below 30% of the median R amplitude are rejected
%   [peaks, idx] = peak_det_amp_threshold(ecg, 1.2/1000, 0.3, [], 'MEDIAN');
%   plot(ecg); hold on; plot(idx, ecg(idx), 'ro');
%
% Revision History:
%   2006: First release
%   2020: Used logical indexing for speed improvement
%   2023: Renamed from deprecated version PeakDetection6 and combined
%       with PeakDetection20
%   2026 (v5.1.0): A record without candidate peak (e.g. all zeros) returns
%       no peak for every level (unchanged here; the Python version raised an
%       error). The half window of peak_det_simple is floor(0.5/ff) also when
%       ff = 1/w (see peak_det_simple).
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1})
    flag = varargin{1};
else
    flag = abs(max(x)) > abs(min(x));
end

if nargin > 4 && ~isempty(varargin{2})
    level = varargin{2};
else
    level = 'MAX';
end

% Candidate peaks: extrema of x over windows of about one beat period
omit_close_peaks = 0;
[peaks, ~] = peak_det_simple(x, ff, flag, omit_close_peaks);

% Reject candidates below th times the reference absolute amplitude
I = find(peaks);
if isempty(I) && any(strcmp(level, {'MAX', 'MEDIAN', 'MEAN'}))
    % no candidate (e.g. an all-zero record): no peak
    peak_indexes = zeros(1, 0);
    return
end
switch level
    case 'MAX'
        mx = max(abs(x(I)));
        J = abs(x(I)) < th * mx;
    case 'MEDIAN'
        med = median(abs(x(I)));
        J = abs(x(I)) < th * med;
    case 'MEAN'
        mn = mean(abs(x(I)));
        J = abs(x(I)) < th * mn;
    otherwise
        error('Unknow level detection method')
end

peaks(I(J)) = 0;
peak_indexes = find(peaks);
