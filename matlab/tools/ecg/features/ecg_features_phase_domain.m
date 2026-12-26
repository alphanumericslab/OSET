function [ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats_all_channels, beats_sqi] = ecg_features_phase_domain(data, peaks, params)
% ecg_features_phase_domain - Phase-domain average beats, beat covariance and per-beat SQI of multichannel ECG.
%
%   Each RR interval (from one R-peak to the next) is linearly warped onto a
%   fixed number of phase bins, so that every beat has the same length
%   regardless of heart-rate variations (the ECG phase domain of Sameni et
%   al., 2008). The warped beats are circularly shifted by half a cycle
%   (fftshift), which centers the R-peak in the beat, and stacked as rows. Per
%   channel, the function returns the bin-wise mean, median, robust weighted
%   mean and robust weighted median beats (robust_weighted_average), the
%   bins x bins covariance matrix of the (optionally Hamming-windowed) beats,
%   and a beat-quality index: the absolute correlation coefficient between
%   each beat and the average beat selected by params.BEAT_AVG_METHOD.
%   Compared with ecg_features_time_domain (fixed-width windows around the
%   R-peaks), the phase-domain representation aligns the P and T waves of
%   beats with different RR intervals at the cost of a heart-rate-dependent
%   time scaling.
%
% Syntax:
%   [ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats, beats_sqi] = ecg_features_phase_domain(data, peaks, params)
%
% Inputs:
%   data: Matrix of input signals (channels x samples; any amplitude unit).
%   peaks: R-peak impulse train (vector of the length of the signal, nonzero at the
%       R-peaks), not the peak indexes.
%   params: A structure with the parameters:
%       - BEAT_AVG_METHOD (required): Average beat used for beats_sqi: 'MEAN', 'MEDIAN',
%           'ROBUST_MEAN' or 'ROBUST_MEDIAN'.
%       - bins: Number of phase bins per beat (default: the median RR interval in
%           samples, rounded).
%       - window: Window for the covariance calculation: true (or any nonempty value other
%           than false/0) for a Hamming window; false, empty or not provided (default) for a
%           rectangular window. beats_sqi is computed without the window.
%
% Outputs:
%   ECG_mean: Phase-domain mean beats (bins x channels; units of data).
%   ECG_median: Phase-domain median beats (bins x channels; units of data).
%   ECG_cov: Phase-domain beat covariance matrices (bins x bins x channels;
%       (units of data)^2). The covariance over the beats needs at least two full
%       beats: NaN with one.
%   ECG_mean_robust: Robust weighted mean beats (bins x channels; units of data).
%   ECG_median_robust: Robust weighted median beats (bins x channels; units of data).
%   stacked_beats: Phase-domain stacked beats (n_full_beats x bins x channels; units
%       of data), where n_full_beats is the number of R-peaks minus one.
%   beats_sqi: Absolute correlation coefficient (unitless, 0 to 1) between each beat
%       and the selected average beat (n_full_beats x channels), as beats_sqi of ecg_features_time_domain.
%       Computed without the window.
%
% Requirements:
%   Signal Processing Toolbox, optional (hamming): only when params.window is set
%
% Notes:
%   The R-peaks fall in bin floor(bins/2) + 1 after the half-cycle shift. At least two
%   R-peaks (one full beat) are needed.
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel
%       electrocardiogram decomposition using periodic component analysis. IEEE
%       Transactions on Biomedical Engineering, 55(8):1935-1940, Aug. 2008,
%       doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2022: First release
%   2023: Renamed from deprecated version PhaseDomainECGFeatures
%   2026: The default number of bins (median RR interval) is rounded: it was not an integer for
%       an even number of beats, so the function errored (fix by the maintainer)
%   2026: Calls linear_warp instead of its deprecated wrapper LinearWarp (same result, no
%       deprecation warning per beat)
%   2026: beats_sqi is the absolute correlation coefficient, as in ecg_features_time_domain (it
%       was squared, so the two SQIs were not on the same scale; by the maintainer)
%   2026 (v5.1.0): ECG_cov is NaN with a single full beat (it was filled with the variance of
%       that beat over its bins; NaN in Python)
%
% Authors:
%   Reza Sameni, 2022-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% R-peak sample indexes; consecutive pairs delimit the full beats
I_peaks = find(peaks);
if ~isfield(params, 'bins') || isempty(params.bins) % number of phase bins
    params.bins = round(median(diff(I_peaks))); % use median of RR-intervals in samples by default
end

n_full_beats = length(I_peaks) - 1;

if ~isfield(params, 'window') || isempty(params.window) || isequal(params.window, false) % window for covariance and correlation calculations
    window = ones(1, params.bins);
else
    window = hamming(params.bins)';
end

% Initialize output variables
ECG_mean = zeros(params.bins, size(data, 1));
ECG_median = zeros(params.bins, size(data, 1));
ECG_mean_robust = zeros(params.bins, size(data, 1));
ECG_median_robust = zeros(params.bins, size(data, 1));
ECG_cov = zeros(params.bins, params.bins, size(data, 1));
beats_sqi = zeros(n_full_beats, size(data, 1));
stacked_beats_all_channels = zeros(n_full_beats, params.bins, size(data, 1));

% Loop through each channel
for ch = 1 : size(data, 1)
    % Preallocate matrix for stacked phase-domain beats
    stacked_beats = zeros(n_full_beats, params.bins);
    
    % Warp each RR interval (both R-peaks included) onto bins + 1 points and drop the
    % last one, which is the next R-peak: the phase grid covers [0, 2*pi) once
    for k = 2 : n_full_beats + 1
        previous_peak = I_peaks(k - 1);
        current_peak = I_peaks(k);
        beat = data(ch, previous_peak : current_peak);
        x_phase_warped = linear_warp(beat, params.bins + 1);
        stacked_beats(k - 1, :) = x_phase_warped(1 : end - 1);
    end

    % Half-cycle circular shift: centers the R-peak, with the end of the RR interval
    % (P wave) before it and its start (ST segment, T wave) after it
    stacked_beats = fftshift(stacked_beats, 2);
    
    % Bin-wise ensemble statistics across beats; the window only weights the covariance
    ECG_mean(:, ch) = mean(stacked_beats, 1);
    ECG_median(:, ch) = median(stacked_beats, 1);
    if n_full_beats > 1
        ECG_cov(:, :, ch) = cov(stacked_beats .* (ones(n_full_beats, 1) * window));
    else
        % one beat: the covariance over the beats is undefined (cov would read the single row
        % as a vector and return its variance over the bins)
        ECG_cov(:, :, ch) = NaN;
    end
    [ECG_mean_robust(:, ch), ~, ECG_median_robust(:, ch), ~] = robust_weighted_average(stacked_beats);

    % Store stacked beats for all channels
    stacked_beats_all_channels(:, :, ch) = stacked_beats;

    % Average beat used as the template for the beat-quality index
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
            error('Unknown averaging method');
    end

    % Absolute correlation coefficient (SQI) between each beat and the corresponding averaged beat
    for kk = 1 : n_full_beats
        r = corrcoef(stacked_beats(kk, :), ECG_avg);
        beats_sqi(kk, ch) = abs(r(1, 2));
    end

end
