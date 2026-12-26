function [data_posterior_est, data_prior_est, n_var] = ecg_den_phase_domain_gp(data, peaks, params)
% ecg_den_phase_domain_gp - An ECG denoiser based on a data-driven Gaussian process (GP) filter in the phase domain.
%
%   The ECG beats are mapped to the cardiac phase domain: the phase
%   (phase_calculator) is zero at each R-peak and advances linearly by
%   2*pi over each RR interval (wrapped to [-pi, pi]), so every beat is
%   time-warped onto the same number of phase bins with aligned R-peaks. In each bin, the ECG samples of all beats
%   are modeled as independent Gaussian variables: their mean (or median)
%   across the beats is the average beat (the GP prior mean), and their
%   variance is the sum of the intrinsic beat-to-beat variance of the ECG
%   and the noise variance. The noise variance is estimated from the bins
%   with the smallest spread (typically the isoelectric segments, where
%   the ECG is most repeatable), and the intrinsic variance is the excess
%   over it. Both the average beat and the intrinsic variance are mapped
%   back to time through a (phase bin x time) indicator matrix (optionally
%   smoothed in phase and time), and each sample is estimated by the
%   Gaussian posterior mean
%     s_hat = (s_var * (x - n_mean) + n_var * s_prior) / (s_var + n_var),
%   a sample-wise Wiener shrinkage of the noisy ECG toward the average
%   beat: where the beats vary little (or the noise is large) the output
%   follows the average beat, elsewhere it follows the data.
%
% Syntax:
%   [data_posterior_est, data_prior_est, n_var] = ecg_den_phase_domain_gp(data, peaks)
%   [data_posterior_est, data_prior_est, n_var] = ecg_den_phase_domain_gp(data, peaks, params)
%
% Inputs:
%   data: Single or multichannel ECG with row-wise channels (channels x samples;
%       any amplitude unit).
%   peaks: R-peak impulse train (1 x samples; 1 at the R-peaks, 0
%       elsewhere), common to all ECG channels.
%   params (optional): Structure of algorithm parameters (all fields
%       optional; omitted or []: all defaults):
%       params.bins: Number of phase bins; made odd if even. Default: the
%           median RR interval in samples.
%       params.BEAT_AVG_METHOD: Beat averaging method, 'MEAN' (default, with
%           a warning) or 'MEDIAN'.
%       params.NOISE_VAR_EST_METHOD: Noise variance estimation method from
%           the per-bin STDs of the average beat: 'MIN' (default; smallest
%           STD), 'AVGLOWER' (pooled variance of the avg_bins smallest-STD
%           bins), 'MEDLOWER' (median variance of the avg_bins smallest-STD
%           bins) or 'PERCENTILE' (the p-th percentile of the STDs).
%       params.avg_bins: Number of bins used by 'AVGLOWER' and 'MEDLOWER'.
%           Default: 3 (with a warning).
%       params.p: Percentile (in percent, 0-100) used by 'PERCENTILE'.
%           Default: 50 (percent: the median of the STDs; with a warning).
%           Before 2026 the default was 0.5 (the 0.5th percentile).
%       params.SMOOTH_PHASE: Smoothing of the (phase x time) mapping
%           matrix: 'BYPASS' (default, none), 'MA' (moving average) or
%           'GAUSSIAN'.
%       params.wlen_phase, params.wlen_time: Moving-average window lengths
%           (bins, samples) for 'MA'. Default: 3 each (with a warning).
%       params.gaussianstd: Standard deviation (matrix samples) of the
%           Gaussian kernel for 'GAUSSIAN'. Default: 3 (with a warning).
%       params.nvar: Stationary noise variance ((units of data)^2), if known; estimated
%           internally when not given.
%       params.nvar_factor: Over/under estimation factor applied to the
%           estimated noise variance. Default: 1.
%       params.n_mean: Noise mean (units of data). Default: 0.
%       params.Q_onset_lead, params.T_offset_lag: (under development)
%           numbers of bins before/after the R-peak between which the
%           average beat is kept; when both are given, the average beat is
%           multiplied by a window made of two sigmoids (useful to suppress
%           the QRS and the ventricular waves, e.g. for P-wave analysis).
%       params.plotresults: true to plot the average beat, the STDs and
%           the filtering results. Default: false.
%
% Outputs:
%   data_posterior_est: Posterior (denoised) ECG estimate, same size and units
%       as data.
%   data_prior_est: Prior ECG estimate (the average beat repeated over
%       time), same size and units as data.
%   n_var: Noise variance ((units of data)^2) used by the filter (of the last channel when
%       estimated per channel).
%
% Requirements:
%   Image Processing Toolbox, optional (imgaussfilt): only for SMOOTH_PHASE 'GAUSSIAN'
%
% Notes:
%   - The R-peaks should be reliable: missed or false peaks distort the
%     phase and therefore the average beat.
%   - An undefined BEAT_AVG_METHOD, NOISE_VAR_EST_METHOD or SMOOTH_PHASE is
%     an error.
%   - Where the signal and noise variances are both zero (s_var + n_var = 0:
%     a flat or all-zero channel, a noise-free periodic record, a single
%     beat), the posterior is the prior (the average beat, which equals the
%     data there), instead of 0/0.
%
% Example:
%   % Denoise a noisy ECG (channels x samples) with known R-peaks, using
%   % the median beat and the pooled variance of the 5 quietest bins:
%   params = struct('BEAT_AVG_METHOD', 'MEDIAN', 'NOISE_VAR_EST_METHOD', 'AVGLOWER', 'avg_bins', 5);
%   ecg_den = ecg_den_phase_domain_gp(ecg_noisy, peaks, params);
%
% References:
%   Dumitru, M., Li, Q., Perez Alday, E. A., Bahrami Rad, A., Clifford,
%   G. D., and Sameni, R. (2023). A data-driven Gaussian process filter
%   for electrocardiogram denoising. arXiv:2301.02607.
%
%   ECG phase domain: Sameni, R., Jutten, C., and Shamsollahi, M. B.
%   (2008). Multichannel electrocardiogram decomposition using periodic
%   component analysis. IEEE Transactions on Biomedical Engineering,
%   55(8), 1935-1940, doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2021: First release
%   2023: Renamed from deprecated version ECGPhaseDomainMAPFilter()
%   2026: Calls ecg_phase_to_matrix (snake_case name of ECGPhaseToMatrix)
%   2026: Default percentile p of NOISE_VAR_EST_METHOD 'PERCENTILE' is 50
%       (percent: the median of the STDs); it was 0.5, the 0.5th percentile
%       (almost the minimum STD), since prctile takes percent.
%   2026 (v5.1.0): Where the estimated signal and noise variances are both
%       zero (a flat channel, a noise-free periodic record, a single beat)
%       the posterior is the prior; it was NaN (0/0). params may be omitted
%       or empty (it was required although all its fields are optional).
%       The results plot (params.plotresults) drew the noisy ECG twice, so
%       its legend named the curves wrongly.
%
% Authors:
%   Reza Sameni, 2021-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(params)
    params = struct;
end

[phase, ~] = phase_calculator(peaks); % phase calculation

if ~isfield(params, 'bins') % number of phase bins
    params.bins = round(median(diff(find(peaks)))); % use median of RR-intervals in samples by default
end

if ~isfield(params, 'NOISE_VAR_EST_METHOD') % noise variance estimation method
    params.NOISE_VAR_EST_METHOD = 'MIN'; % Min variance across average beat, by default
end

if ~isfield(params, 'SMOOTH_PHASE') % phase smoothing method
    params.SMOOTH_PHASE = 'BYPASS'; % no smoothing, by default
end

if ~isfield(params, 'n_mean') % noise average
    params.n_mean = 0; % zero, by default
end

if ~isfield(params, 'BEAT_AVG_METHOD') % beat averaging method
    params.BEAT_AVG_METHOD = 'MEAN';
    warning(['Beat averaging method not defined; using ', params.BEAT_AVG_METHOD, ' as default']);
end

if ~isfield(params, 'nvar_factor') % noise variance over/under estimation factor
    params.nvar_factor = 1;
end

% Odd number of bins, so the R-peak falls in a central bin
if(mod(params.bins, 2) == 0)
    params.bins = params.bins + 1;
end

% Shift the phase by half a bin width (2*pi/bins) so the bins of the
% mapping matrix are centered on the bin phases of the average beat
phaseshift = pi/params.bins;
pphase = phase_shifter(phase, phaseshift); % phase shifting to compensate half a bin shift

M = ecg_phase_to_matrix(pphase, params.bins); % Convert ECG phase into a (phase x time) matrix

data_prior_est = zeros(size(data));
data_posterior_est = zeros(size(data));
for ch = 1 : size(data, 1)
    x = data(ch, :); % the active channel

    % Per-bin statistics across the beats: average beat (prior mean) and
    % STD (signal variability plus noise)
    [ECG_mean, ECG_std, meanphase, ECG_median, ECGSamplesPerBin] = avg_beat_calculator_phase_domain(x, phase, params.bins, 1); % mean ECG extraction

    switch params.BEAT_AVG_METHOD
        case 'MEAN'
            ECG_avg = ECG_mean;
        case 'MEDIAN'
            ECG_avg = ECG_median;
    end

    % Under development: shape the average beat with a two-sigmoid window
    % between Q_onset_lead bins before and T_offset_lag bins after the
    % R-peak bin, for QRS and ventricular wave suppression (useful for
    % P-wave detection). The commented blocks below are alternative windows
    % (Hamming, Gaussian) kept for reference.
    if isfield(params, 'Q_onset_lead') && ~isempty(params.Q_onset_lead) && ...
       isfield(params, 'T_offset_lag') && ~isempty(params.T_offset_lag)

        %{
        if(mod(params.avg_beat_shaping_window, 2) == 0)
            params.avg_beat_shaping_window = params.avg_beat_shaping_window + 1;
        end
        %}

        %{
        params.avg_beat_shaping_window = min(params.bins, params.avg_beat_shaping_window);
        zero_padding_wings = (params.bins - params.avg_beat_shaping_window) / 2;
        window = hamming(params.avg_beat_shaping_window);
        shape_window = [zeros(1, zero_padding_wings), window', zeros(1, zero_padding_wings)];
        %}

        %{
        nn_ = (1:length(ECG_avg));
        shape_window = exp(-(nn_ - ceil(length(ECG_avg)/2)).^2/(2*params.avg_beat_shaping_window^2));
        %}
        shape_window = SigmoidFunction(length(ECG_avg), ceil(length(ECG_avg)/2) - params.Q_onset_lead, 2.0) - ...
                       SigmoidFunction(length(ECG_avg), ceil(length(ECG_avg)/2) + params.T_offset_lag, 1.0);

        ECG_avg = ECG_avg .* shape_window;
    end

    % Noise STD from the bins with the smallest spread across beats, where
    % the ECG is most repeatable and the spread is mostly noise
    switch params.NOISE_VAR_EST_METHOD
        case 'MIN' % Method 1: min std
            noise_std_est = min(ECG_std);
        case 'AVGLOWER' % Method 2: average of the smallest std
            if ~isfield(params, 'avg_bins')
                params.avg_bins = 3;
                warning(['Undefined numer of averaging bins; using ', num2str(params.avg_bins) ' as default']);
            end
            [ECG_std_up_sorted, std_sorted_indexes] = sort(ECG_std);
            ECGSamplesPerBin_sorted = ECGSamplesPerBin(std_sorted_indexes);
            bns = 1 : params.avg_bins;
            noise_std_est = sqrt(sum(ECG_std_up_sorted(bns).^2 .* (ECGSamplesPerBin_sorted(bns) - 1)) / (sum(ECGSamplesPerBin_sorted(bns)) - 1)); % pooled variance: per-bin sums of squared deviations, normalized by the total count minus one
        case 'MEDLOWER' % Method 3: median of the smallest std
            if ~isfield(params, 'avg_bins')
                params.avg_bins = 3;
                warning(['Undefined numer of averaging bins; using ', num2str(params.avg_bins) ' as default']);
            end
            ECG_std_up_sorted = sort(ECG_std);
            noise_std_est = sqrt(median(ECG_std_up_sorted(1 : params.avg_bins).^2)); % median of the variances (not of the STDs), then back to an STD
        case 'PERCENTILE' % Method 4: percentiles
            if ~isfield(params, 'p')
                params.p = 50;
                warning('Undefined averaging percentile; using 50 (percent, the median) as default');
            end
            noise_std_est = prctile(ECG_std, params.p); % p-th percentile (p in percent)
        otherwise
            error('Undefined noise variance estimation method');
    end

    if ~isfield(params, 'nvar')
        n_var = params.nvar_factor * noise_std_est^2; % noise variance estimate
    else
        n_var = params.nvar;
    end

    ECG_intrinsic_var = max(0, ECG_std.^2 - n_var); % average beat variance estimate

    % Smooth the phase-time mapping matrix in phase and time, which spreads
    % each sample over neighboring bins and absorbs small phase errors
    switch params.SMOOTH_PHASE
        case 'BYPASS'
            M_smoothed = M;
        case 'MA'
            if ~isfield(params, 'wlen_time')
                params.wlen_time = 3;
                warning(['Undefined time smoothing window length; using ', num2str(params.wlen_time) ' as default']);
            end
            if ~isfield(params, 'wlen_phase')
                params.wlen_phase = 3;
                warning(['Undefined phase smoothing window length; using ', num2str(params.wlen_phase) ' as default']);
            end
            M_smoothed = filter2(ones(params.wlen_phase, params.wlen_time)/(params.wlen_phase * params.wlen_time), M);
        case 'GAUSSIAN'
            if ~isfield(params, 'gaussianstd')
                params.gaussianstd = 3;
                warning(['Undefined gaussian smoothing window length; using ', num2str(params.gaussianstd) ' as default']);
            end
            M_smoothed = imgaussfilt(M, params.gaussianstd);
    end

    % Map the average beat and its intrinsic variance back to time
    data_prior_est(ch, :) = ECG_avg * M_smoothed; % prior estimate based on average beat repetition over time
    s_var = ECG_intrinsic_var * M_smoothed; % ECG beat variance estimate repeated over time

    % MAP (posterior mean) estimate of each sample for a Gaussian ECG
    % sample N(prior, s_var) in additive Gaussian noise N(n_mean, n_var)
    % (the prior where both variances are zero, instead of 0/0)
    den = s_var + n_var;
    zero_den = den == 0;
    den(zero_den) = 1;
    data_posterior_est(ch, :) = (s_var .* (x - params.n_mean) + n_var * data_prior_est(ch, :)) ./ den;
    data_posterior_est(ch, zero_den) = data_prior_est(ch, zero_den);

    if isfield(params, 'plotresults')
        if params.plotresults == true
            figure
            errorbar(meanphase, ECG_avg, ECG_std/2);
            hold on
            plot(meanphase, ECG_avg);
            grid
            legend('Errorbar', 'Average ECG');
            title('Average ECG beat \pm STD');
            xlabel('Phase (rad)');
            ylabel('Amplitude');
            set(gca, 'fontsize', 16)

            figure
            plot(meanphase, ECG_std);
            hold on
            plot(meanphase, sqrt(ECG_intrinsic_var));
            plot(meanphase, sqrt(n_var)*ones(1, params.bins));
            grid
            legend('Signal+Noise STD', 'Signal STD', 'Noise STD');
            title('Signal and noise STDs');
            xlabel('Phase (rad)');
            ylabel('Amplitude');
            set(gca, 'fontsize', 16)

            figure
            plot(sort(ECG_std));
            grid
            title('Sample STDs across the average beat (sorted)');
            xlabel('Sorted bin index');
            ylabel('STDd');
            set(gca, 'fontsize', 16)

            figure
            plot(x, 'linewidth', 2)
            hold on
            plot(data_prior_est(ch, :), 'linewidth', 2)
            plot(data_posterior_est(ch, :), 'linewidth', 2)
            grid
            legend('Noisy ECG', 'Prior ECG estimate', 'Posterior ECG estimate')
            xlabel('time (samples)');
            ylabel('Amplitude');
            title('Filtering results');
            set(gca, 'fontsize', 16)
        end
    end
end
end

function y = SigmoidFunction(len, center, alpha)
% SigmoidFunction - Logistic function 1/(1 + exp(-alpha*(t - center))) on
% t = 1..len: rises from 0 to 1 around center, with slope set by alpha.
t = 1 : len;
y = 1 ./ (1 + exp(-alpha*(t-center)));
end
