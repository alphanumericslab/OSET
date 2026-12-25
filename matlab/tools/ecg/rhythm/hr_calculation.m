function [hr, peaks, hr_period_std] = hr_calculation(x, f, fs, varargin)
% hr_calculation - Average heart rate (beats per minute) of an ECG segment from detected R-peaks.
%
%   Detects the R-peaks with a local-extremum search (peak_det_local_search)
%   and returns the average heart rate over the segment, 60*fs divided by the
%   mean, median or trimmed mean of the RR intervals (in samples).
%
%   The local search looks for one extremum in every window of about one
%   expected beat period (fs/f samples); f is therefore a prior on the heart
%   rate: beats closer than half that period are missed, and for beat periods
%   much longer than fs/f secondary extrema (e.g. large T waves) can be
%   detected (see peak_det_local_search). The search runs on one of the
%   following signals:
%     - the ECG itself ('LOCAL-PEAKS'); the peak polarity follows the larger of
%       max(x) and |min(x)|;
%     - its power envelope ('POWER-ENVELOPE'): x.^2 smoothed by a zero-phase
%       moving average of params.wlen samples (applied forward and backward),
%       which merges the QRS lobes into one positive bump and is insensitive
%       to the QRS polarity;
%     - the power envelope, followed by a refinement ('LOCAL-PEAKS-REFINED'):
%       each envelope peak is moved to the largest |x| within +/-params.wlen/2
%       samples, so the R-peak is located on the ECG rather than on the
%       smoother envelope;
%     - a multi-lead envelope ('MULTI-LEAD-POWER-ENVELOPE'): the square root
%       of the sum over leads of the per-lead power envelopes, which uses all
%       leads and is robust to a low-amplitude or noisy lead.
%   The median and the trimmed mean are robust to missed or false beats; the
%   mean is exact for a clean, regular rhythm. hr_from_peaks computes the
%   median and trimmed-mean rates from a given R-peak impulse train.
%
% Syntax:
%   [hr, peaks, hr_period_std] = hr_calculation(x, f, fs)
%   [hr, peaks, hr_period_std] = hr_calculation(x, f, fs, peak_det_method, averaging_method, params)
%
% Inputs:
%   x: ECG, a vector (row or column), or a channels x samples matrix for
%       'MULTI-LEAD-POWER-ENVELOPE' (any amplitude unit).
%   f: Approximate heart rate (Hz), e.g. 1.2 for 72 BPM.
%   fs: Sampling frequency (Hz).
%   peak_det_method (optional): 'LOCAL-PEAKS' (default), 'LOCAL-PEAKS-REFINED',
%       'POWER-ENVELOPE' or 'MULTI-LEAD-POWER-ENVELOPE' (see above).
%   averaging_method (optional): 'mean' (default), 'median' or 'trmean'
%       (trimmed mean).
%   params (optional): Structure with the fields
%       wlen: Moving-average length of the power envelope (samples), required
%           by the envelope methods; typically about a QRS width (e.g. 50 ms).
%       trim: Number of RR intervals removed at each end of the sorted
%           intervals before averaging, required by 'trmean'.
%   Empty arguments ([]) take the defaults.
%
% Outputs:
%   hr: Average heart rate (beats per minute).
%   peaks: R-peak impulse train, one value per sample (ones at the R-peaks).
%   hr_period_std: Standard deviation of the RR intervals used for hr
%       (samples); for 'mean' and 'median' all intervals, for 'trmean' the
%       trimmed intervals.
%
% Requirements:
%   Signal Processing Toolbox, optional (filtfilt): only for peak_det_method 'LOCAL-PEAKS-REFINED',
%     'POWER-ENVELOPE' or 'MULTI-LEAD-POWER-ENVELOPE'
%
% Notes:
%   - Remove the baseline wander before calling (e.g. with a high-pass
%     filter); the local search and the power envelope are biased by it.
%   - Fewer than two detected R-peaks give no RR interval and hr is NaN; a
%     trim that removes all intervals also gives NaN.
%
% Example:
%   % Synthetic ECG-like pulse train at 72 BPM, sampled at 500 Hz
%   fs = 500; t = (0 : 5000 - 1)/fs;
%   x = zeros(size(t));
%   for r = 0.4 : 60/72 : 10, x = x + exp(-0.5*((t - r)/0.01).^2); end
%   x = x + 0.02*randn(size(t));
%   hr = hr_calculation(x, 1.2, fs)                                        % about 72
%   hr = hr_calculation(x, 1.2, fs, 'POWER-ENVELOPE', 'median', struct('wlen', 25))
%
% Revision History:
%   2009: First release
%   2023: Combined the deprecated versions HRCalculation1 to HRCalculation4
%   2026: Help rewritten (method, inputs and outputs)
%
% Authors:
%   Reza Sameni, 2009-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional arguments: [] or absent takes the default
if nargin > 3 && ~isempty(varargin{1})
    peak_det_method = varargin{1};
else
    peak_det_method = 'LOCAL-PEAKS';
end

if nargin > 4 && ~isempty(varargin{2})
    averaging_method = varargin{2};
else
    averaging_method = 'mean';
end

if nargin > 5 && ~isempty(varargin{3})
    params = varargin{3};
end

% R-peak detection on the ECG or on its (multi-lead) power envelope. The
% envelope filtfilt(ones(1, wlen), wlen, x.^2) is a zero-phase moving average
% of the instantaneous power; it is positive, so its peaks are searched with
% flag = 1 (positive peaks).
switch peak_det_method
    case 'LOCAL-PEAKS'
        peaks = peak_det_local_search(x, f/fs);
    case 'LOCAL-PEAKS-REFINED'
        % Coarse peaks on the envelope, then each one moved to the largest |x|
        % within +/-wlen/2 samples (the envelope peak lags or leads the R-peak
        % for asymmetric QRS complexes)
        half_wlen = round(params.wlen/2);
        T = length(x);
        x_power_envelope = filtfilt(ones(1, params.wlen), params.wlen, x.^2);
        peaks0 = peak_det_local_search(x_power_envelope, f/fs, 1);
        I0 = find(peaks0);
        I0_len = length(I0);
        peaks = zeros(size(peaks0));
        for i = 1 : I0_len
            index = max(I0(i) - half_wlen, 1) : min(I0(i) + half_wlen, T);
            [~, ii] = max(abs(x(index)));
            peaks(index(1) + ii - 1) = 1;
        end
    case 'POWER-ENVELOPE'
        x_power_envelope = filtfilt(ones(1, params.wlen), params.wlen, x.^2);
        peaks = peak_det_local_search(x_power_envelope, f/fs, 1);
    case 'MULTI-LEAD-POWER-ENVELOPE'
        % Per-lead power envelopes (rows of x), combined as the root of their
        % sum: an RMS-like amplitude over the leads
        x_power_envelope = zeros(size(x));
        for k = 1 : size(x_power_envelope, 1)
            x_power_envelope(k, :) = filtfilt(ones(1, params.wlen), params.wlen, x(k, :).^2);
        end
        x_combined_envelopes = sqrt(sum(x_power_envelope, 1));
        peaks = peak_det_local_search(x_combined_envelopes, f/fs, 1);
    otherwise
        error('undefined peak detection method');
end

% RR intervals (samples) between consecutive R-peaks
I = find(peaks);
rr_intervals = diff(I);

% Average RR interval converted to beats per minute: 60*fs/RR
switch averaging_method
    case 'mean' % Mean approach
        hr = 60 * fs / mean(rr_intervals);
        hr_period_std = std(rr_intervals);
    case 'median' % Median approach
        hr = 60 * fs / median(rr_intervals);
        hr_period_std = std(rr_intervals);
    case 'trmean' % Trimmed-mean approach: the trim shortest and trim longest intervals are dropped
        rr_intervals = sort(rr_intervals);
        hr = 60 * fs / mean(rr_intervals(params.trim + 1:end - params.trim));
        hr_period_std = std(rr_intervals(params.trim + 1:end - params.trim));
    otherwise
        error('undefined averaging method');
end
