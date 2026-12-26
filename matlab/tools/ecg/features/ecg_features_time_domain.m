function [ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats, beats_sqi] = ecg_features_time_domain(data, peaks, params)
% ecg_features_time_domain - Time-domain average beats, beat covariance matrices and per-beat quality indexes of a multichannel ECG.
%
%   The beats of every channel are stacked in a beats x width matrix, each
%   beat centered on its R-peak (event_stacker; beats near the record ends
%   are zero-padded). Over the beats, the function computes the sample-wise
%   mean and median beats, the robust weighted mean and median beats of
%   robust_weighted_average (each beat weighted by the inverse of its
%   residual variance around the mean or median beat, so that noisy beats
%   count less), and the width x width covariance matrix of the (optionally
%   Hamming-windowed) beats. The signal quality index of a beat is the
%   absolute correlation coefficient between the beat and the average beat
%   selected by params.BEAT_AVG_METHOD (both windowed): close to 1 for a
%   beat of the dominant morphology, low for noisy or ectopic beats.
%
% Syntax:
%   [ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats, beats_sqi] = ecg_features_time_domain(data, peaks, params)
%
% Inputs:
%   data: Multichannel ECG, channels x samples (any amplitude unit).
%   peaks: R-peak impulse train (vector of the length of the signal, nonzero at the
%       R-peaks), not the peak indexes; at least two R-peaks when
%       params.width is not given.
%   params: Structure with the fields:
%           - params.BEAT_AVG_METHOD (required): Average beat used for beats_sqi:
%                            'MEAN', 'MEDIAN', 'ROBUST_MEAN' or 'ROBUST_MEDIAN'
%           - params.width: Beat window length in samples, odd (optional; default: the
%                            maximum RR interval, made odd; an even value is
%                            increased by one with a warning)
%           - params.window: Window for the covariance and correlation calculations (optional):
%                            true (or any nonempty value other than false/0) for a Hamming
%                            window; false, empty or not provided for a rectangular window.
%
% Outputs:
%   ECG_mean: Mean beat, width x channels (units of data)
%   ECG_median: Median beat, width x channels (units of data)
%   ECG_cov: Beat covariance matrices, width x width x channels ((units of data)^2). The
%       covariance over the beats needs at least two beats: NaN with one.
%   ECG_mean_robust: Robust weighted mean beat, width x channels (units of data)
%   ECG_median_robust: Robust weighted median beat, width x channels (units of data)
%   stacked_beats: Stacked beats, beats x width x channels (units of data)
%   beats_sqi: Signal quality index of each beat, beats x channels (unitless, 0 to 1):
%       absolute correlation coefficient between the (windowed) beat and the (windowed)
%       average beat, as beats_sqi of ecg_features_phase_domain (which is unwindowed).
%
% Requirements:
%   Signal Processing Toolbox, optional (hamming): only when params.window is set
%
% Example:
%   % Average beats and beat quality of a 12-lead ECG with R-peaks from peak_det_likelihood
%   peaks = zeros(1, size(data, 2)); peaks(r_peak_indexes) = 1;
%   params = struct('BEAT_AVG_METHOD', 'ROBUST_MEDIAN', 'width', 2*round(0.35*fs) + 1);
%   [mn, md, C, mn_r, md_r, beats, sqi] = ecg_features_time_domain(data, peaks, params);
%   plot(md_r)   % one robust median beat per lead, centered on the R-peak
%
% Revision History:
%   2022: First release
%   2023: Renamed from deprecated version TimeDomainECGFeatures
%   2026: An empty params.window selects the rectangular window, as in
%       ecg_features_phase_domain (it selected the Hamming window).
%   2026 (v5.1.0): ECG_cov is NaN with a single beat (it was filled with the variance of that
%       beat over its samples; NaN in Python)
%
% Authors:
%   Reza Sameni, 2022-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

I_peaks = find(peaks);
n_beats = length(I_peaks);

% Beat width: by default the longest RR interval (one cardiac cycle around each R-peak); odd so that the
% R-peak is the center sample
if ~isfield(params, 'width') || isempty(params.width)
    params.width = max(diff(I_peaks)); % use max of RR-intervals in samples by default
    if mod(params.width, 2) == 0
        params.width = params.width + 1; % Make window-length odd if even
    end
else
    % Make window-length odd if otherwise
    if mod(params.width, 2) == 0
        params.width = params.width + 1;
        warning('event_width must be odd valued. Automatically modified to the closest greater odd value.');
    end
end

% Window applied to the beats for the covariance and the SQI (tapers the beat edges, which hold the
% neighboring beats); rectangular by default
if ~isfield(params, 'window') || isempty(params.window) || isequal(params.window, false)
    window = ones(1, params.width); % rectangular window
else
    window = hamming(params.width)'; % Hamming window
end

ECG_mean = zeros(params.width, size(data, 1));
ECG_median = zeros(params.width, size(data, 1));
ECG_mean_robust = zeros(params.width, size(data, 1));
ECG_median_robust = zeros(params.width, size(data, 1));
ECG_cov = zeros(params.width, params.width, size(data, 1));
beats_sqi = zeros(n_beats, size(data, 1));
stacked_beats = zeros(n_beats, params.width, size(data, 1));

% Per channel: stack the beats, then average them and measure each beat against the average
for ch = 1 : size(data, 1)
    stacked_beats(:, :, ch) = event_stacker(data(ch, :), I_peaks, params.width);

    ECG_mean(:, ch) = mean(stacked_beats(:, :, ch), 1); % Compute mean beat
    ECG_median(:, ch) = median(stacked_beats(:, :, ch), 1); % Compute median beat
    if n_beats > 1
        ECG_cov(:, :, ch) = cov(stacked_beats(:, :, ch) .* (ones(n_beats, 1) * window)); % Compute beat covariance matrix
    else
        % one beat: the covariance over the beats is undefined (cov would read the single row as a
        % vector and return its variance over the samples)
        ECG_cov(:, :, ch) = NaN;
    end
    
    % Robust averages: beats weighted by the inverse of their residual variance (noisy beats count less)
    [ECG_mean_robust(:, ch), ~, ECG_median_robust(:, ch), ~] = robust_weighted_average(stacked_beats(:, :, ch));

    % Average beat used as the reference of the beat quality index
    switch params.BEAT_AVG_METHOD
        case 'MEAN'
            ECG_avg = ECG_mean(:, ch)';
        case 'MEDIAN'
            ECG_avg = ECG_median(:, ch)';
        case 'ROBUST_MEAN'
            ECG_avg = ECG_mean_robust(:, ch)';
        case 'ROBUST_MEDIAN'
            ECG_avg = ECG_median_robust(:, ch)';
        otherwise
            error('unknown averaging method');
    end

    % Beat SQI: absolute correlation of each (windowed) beat with the (windowed) average beat
    for kk = 1 : n_beats
        r = corrcoef(stacked_beats(kk, :, ch) .* window, ECG_avg .* window);
        beats_sqi(kk, ch) = abs(r(1, 2));
    end
end

end
