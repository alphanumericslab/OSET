function [data_posterior_est, data_prior_est, n_var] = ecg_den_time_domain_gp(data, peaks, params)
% ecg_den_time_domain_gp - An ECG denoiser based on a data-driven Gaussian process (GP) MAP estimator in the time domain.
%
%   Time-domain counterpart of ecg_den_phase_domain_gp. The beats are
%   stacked in fixed-length windows centered on the R-peaks (window length:
%   the longest RR interval, or the longer of the segments before the first
%   and after the last R-peak, plus one, made odd, so consecutive windows
%   overlap and every sample between the first and last R-peaks is
%   covered). Across the beats, each sample of
%   the window is modeled as an independent Gaussian variable whose mean
%   is the average beat (robust weighted mean, median or best beat from
%   robust_weighted_average) and whose variance is the intrinsic
%   beat-to-beat variance of the ECG plus the noise variance. The noise
%   variance is estimated from the window samples with the smallest spread
%   (typically the isoelectric segments) and the intrinsic variance is the
%   excess over it. A (window sample x time) matrix maps the average beat
%   back to every time sample; where windows of neighboring beats overlap,
%   their estimates are fused as independent Gaussians (inverse-variance
%   weighting), and before the first and after the last beat the mapping
%   is mirrored from the neighboring beat. Each sample is then estimated by
%   the Gaussian posterior mean
%     s_hat = (s_var * (x - n_mean) + n_var * s_prior) / (s_var + n_var),
%   a sample-wise Wiener shrinkage of the noisy ECG toward the average
%   beat. Unlike the phase-domain filter, the beats are not time-warped, so
%   the average beat is sharper around the R-peak and blurred far from it
%   when the heart rate varies.
%
% Syntax:
%   [data_posterior_est, data_prior_est, n_var] = ecg_den_time_domain_gp(data, peaks)
%   [data_posterior_est, data_prior_est, n_var] = ecg_den_time_domain_gp(data, peaks, params)
%
% Inputs:
%   data: Single or multichannel ECG with row-wise channels (channels x samples;
%       any amplitude unit).
%   peaks: R-peak impulse train (1 x samples; 1 at the R-peaks, 0
%       elsewhere), common to all ECG channels.
%   params (optional): Structure of algorithm parameters (all fields
%       optional; omitted or []: all defaults):
%       params.BEAT_AVG_METHOD: Beat averaging method, 'MEAN' (default, with
%           a warning), 'MEDIAN' or 'BEST-BEAT' (see robust_weighted_average).
%       params.NOISE_VAR_EST_METHOD: Noise variance estimation method from
%           the per-sample STDs of the average beat: 'MIN' (default;
%           smallest STD), 'AVGLOWER' (pooled variance of the avg_bins
%           smallest-STD samples), 'MEDLOWER' (median variance of the
%           avg_bins smallest-STD samples) or 'PERCENTILE' (the p-th
%           percentile of the STDs).
%       params.avg_bins: Number of average-beat samples used by 'AVGLOWER'
%           and 'MEDLOWER'. Default: 3 (with a warning).
%       params.p: Percentile (in percent, 0-100) used by 'PERCENTILE'.
%           Default: 50 (percent: the median of the STDs; with a warning).
%           Before 2026 the default was 0.5 (the 0.5th percentile).
%       params.nvar: Stationary noise variance ((units of data)^2), if known; estimated
%           internally when not given.
%       params.nvar_factor: Over/under estimation factor applied to the
%           estimated noise variance. Default: 1.
%       params.n_mean: Noise mean (units of data). Default: 0.
%       params.Q_onset_lead, params.T_offset_lag: (under development)
%           numbers of samples before/after the R-peak between which the
%           average beat is kept; when both are given, the average beat is
%           multiplied by a window made of two sigmoids (useful to suppress
%           the QRS and the ventricular waves, e.g. for P-wave analysis).
%       params.plotresults: true to plot the average beat, the STDs and
%           the filtering results. Default: false.
%
% Outputs:
%   data_posterior_est: Posterior (denoised) ECG estimate, same size and units
%       as data.
%   data_prior_est: Prior ECG estimate (the average beat placed at every
%       beat, overlaps fused), same size and units as data.
%   n_var: Noise variance ((units of data)^2) used by the filter (of the last channel when
%       estimated per channel).
%
% Notes:
%   - peaks is a row vector; the R-peaks should be reliable.
%   - Where two or more overlapping estimates all have zero intrinsic
%     variance, the prior is their mean and the posterior equals the prior.
%   - An undefined NOISE_VAR_EST_METHOD is an error.
%   - Where the signal and noise variances are both zero (s_var + n_var = 0:
%     a flat or all-zero channel, a noise-free periodic record, a single
%     beat), the posterior is the prior (the average beat, which equals the
%     data there), instead of 0/0.
%
% Example:
%   % Denoise a noisy ECG (channels x samples) with known R-peaks, using
%   % the robust weighted median beat:
%   params = struct('BEAT_AVG_METHOD', 'MEDIAN', 'NOISE_VAR_EST_METHOD', 'MIN');
%   ecg_den = ecg_den_time_domain_gp(ecg_noisy, peaks, params);
%
% References:
%   Dumitru, M., Li, Q., Perez Alday, E. A., Bahrami Rad, A., Clifford,
%   G. D., and Sameni, R. (2023). A data-driven Gaussian process filter
%   for electrocardiogram denoising. arXiv:2301.02607.
%
% Revision History:
%   2021: First release
%   2023: Renamed from deprecated version ECGTimeDomainMAPFilter()
%   2026: Overlapping beats are combined using all their average-beat
%       samples (previously only the last one). Plot option fixed (it used
%       params.bins, a parameter of the phase-domain filter); help lists
%       the parameters this function reads.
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

if ~isfield(params, 'NOISE_VAR_EST_METHOD') % noise variance estimation method
    params.NOISE_VAR_EST_METHOD = 'MIN'; % Min variance across average beat, by default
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

% Beat window: the longest RR interval (including the segments before the
% first and after the last R-peak) plus one, made odd and centered on the
% R-peak, so that the windows of consecutive beats cover every sample
SignalLen = size(data, 2);
peak_indexes = find(peaks);
NumBeats = length(peak_indexes);
event_width = max(diff([1, peak_indexes, SignalLen])) + 1; % Add the first and last indexes
if(mod(event_width, 2) == 0)
    event_width = event_width + 1;
end
half_len = floor(event_width/2); % Half the window length

% Time to average-beat mapping matrix: column n flags the window samples of
% all beats that cover time n (computed on a zero-padded axis, then cropped)
M = zeros(event_width, SignalLen + 2 * event_width);
for kk = 1 : NumBeats
    cols = peak_indexes(kk) + (-half_len : half_len) + event_width;
    M(:, cols) = M(:, cols) + eye(event_width);
end
M = M(:, event_width + 1 : event_width + SignalLen);

% Fill the samples before the first and after the last beat window by
% mirroring the mapping of the neighboring samples in time
first_set_index = peak_indexes(1) - half_len;
for m = 1 : first_set_index - 1
    M(:, m) = M(end:-1:1, 2*first_set_index - m - 1); % mirror of the pattern after the first window start
end
last_set_index = peak_indexes(end) + half_len;
for m = last_set_index + 1 : SignalLen
    M(:, m) = M(end:-1:1, 2*last_set_index - m + 1); % mirror of the pattern before the last window end
end

data_prior_est = zeros(size(data));
data_posterior_est = zeros(size(data));
for ch = 1 : size(data, 1)
    x = data(ch, :); % the active channel

    % Stack the beats and compute the average beat and its per-sample
    % variance across the beats
    stacked_beats = event_stacker(x, peak_indexes, event_width);
    [ECG_mean, ECG_var_mn, ECG_median, ECG_var_md, ECG_best, ECG_var_best] = robust_weighted_average(stacked_beats);
    sample_indexes = (0 : size(stacked_beats, 2) - 1) - (size(stacked_beats, 2)/2);

    switch params.BEAT_AVG_METHOD
        case 'MEAN'
            ECG_avg = ECG_mean;
            ECG_std = sqrt(ECG_var_mn);
        case 'MEDIAN'
            ECG_avg = ECG_median;
            ECG_std = sqrt(ECG_var_md);
        case 'BEST-BEAT'
            ECG_avg = ECG_best;
            ECG_std = sqrt(ECG_var_best);
    end

    % Under development: shape the average beat with a two-sigmoid window
    % between Q_onset_lead samples before and T_offset_lag samples after
    % the R-peak, for QRS and ventricular wave suppression (useful for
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
        params.avg_beat_shaping_window = min(event_width, params.avg_beat_shaping_window);
        zero_padding_wings = (event_width - params.avg_beat_shaping_window) / 2;
        window = hamming(params.avg_beat_shaping_window);
        shape_window = [zeros(1, zero_padding_wings), window', zeros(1, zero_padding_wings)];
        %}

        %{
        nn_ = (1:length(ECG_avg));
        shape_window = exp(-(nn_ - ceil(length(ECG_avg)/2)).^2/(2*params.avg_beat_shaping_window^2));
        %}
        shape_window = SigmoidFunction(length(ECG_avg), ceil(length(ECG_avg)/2) - params.Q_onset_lead, 2.0) - ...
            SigmoidFunction(length(ECG_avg), ceil(length(ECG_avg)/2) + params.T_offset_lag, 0.5);

        ECG_avg = ECG_avg .* shape_window;
    end

    % Noise STD from the window samples with the smallest spread across
    % beats, where the ECG is most repeatable and the spread is mostly noise
    switch params.NOISE_VAR_EST_METHOD
        case 'MIN' % Method 1: min std
            noise_std_est = min(ECG_std);
        case 'AVGLOWER' % Method 2: average of the smallest std
            if ~isfield(params, 'avg_bins')
                params.avg_bins = 3;
                warning(['Undefined numer of averaging bins; using ', num2str(params.avg_bins) ' as default']);
            end
            [ECG_std_up_sorted, ~] = sort(ECG_std);
            bns = 1 : params.avg_bins;
            noise_std_est = sqrt(sum(ECG_std_up_sorted(bns).^2 * (NumBeats - 1)) / (NumBeats * length(bns) - 1)); % pooled variance: sums of squared deviations (NumBeats per sample), normalized by the total count minus one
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

    % Prior mean and variance at each time sample: fuse the average-beat
    % samples of all overlapping windows as independent Gaussian estimates
    % m_i with variances v_i (inverse-variance weighting),
    %   mean = sum(m_i / v_i) / sum(1 / v_i), var = 1 / sum(1 / v_i),
    % written with the products prod_{j~=i} v_j so that zero variances are
    % allowed (a zero-variance estimate is taken as exact)
    s_equiv_vars = zeros(1, SignalLen);
    for nn = 1 : SignalLen
        non_zeros_bins = find(M(:, nn));
        if isempty(non_zeros_bins)
            error('Empty column in mapping matrix');
        elseif isscalar(non_zeros_bins) % only one point
            data_prior_est(ch, nn) = ECG_avg(non_zeros_bins);
            s_equiv_vars(nn) = ECG_intrinsic_var(non_zeros_bins);
        else % more than one point to average
            partial_prod_vars = zeros(1, length(non_zeros_bins));
            for bb = 1 : length(non_zeros_bins)
                non_zeros_excluding_current_ensemble = non_zeros_bins;
                non_zeros_excluding_current_ensemble(bb) = [];
                partial_prod_vars(bb) = prod(ECG_intrinsic_var(non_zeros_excluding_current_ensemble));
            end
            sum_partial_prod_vars = sum(partial_prod_vars);
            if sum_partial_prod_vars > 0
                data_prior_est(ch, nn) = sum(ECG_avg(non_zeros_bins) .* partial_prod_vars) / sum_partial_prod_vars;
                s_equiv_vars(nn) = prod(ECG_intrinsic_var(non_zeros_bins)) / sum_partial_prod_vars;
            else % several exact (zero-variance) estimates: their mean
                data_prior_est(ch, nn) = mean(ECG_avg(non_zeros_bins));
                s_equiv_vars(nn) = 0;
            end
        end

    end

    % MAP (posterior mean) estimate of each sample for a Gaussian ECG
    % sample N(prior, s_equiv_vars) in additive Gaussian noise N(n_mean, n_var)
    % (the prior where both variances are zero, instead of 0/0)
    den = s_equiv_vars + n_var;
    zero_den = den == 0;
    den(zero_den) = 1;
    data_posterior_est(ch, :) = (s_equiv_vars .* (x - params.n_mean) + n_var * data_prior_est(ch, :)) ./ den;
    data_posterior_est(ch, zero_den) = data_prior_est(ch, zero_den);

    if isfield(params, 'plotresults')
        if params.plotresults == true
            figure
            errorbar(sample_indexes, ECG_avg, ECG_std/2);
            hold on
            plot(sample_indexes, ECG_avg);
            grid
            legend('Errorbar', 'Average ECG');
            title('Average ECG beat \pm STD');
            xlabel('Time relative to the R-peak (samples)');
            ylabel('Amplitude');
            set(gca, 'fontsize', 16)

            figure
            plot(sample_indexes, ECG_std);
            hold on
            plot(sample_indexes, sqrt(ECG_intrinsic_var));
            plot(sample_indexes, sqrt(n_var)*ones(1, length(sample_indexes)));
            grid
            legend('Signal+Noise STD', 'Signal STD', 'Noise STD');
            title('Signal and noise STDs');
            xlabel('Time relative to the R-peak (samples)');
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
% SigmoidFunction - Logistic function 1/(1 + exp(-alpha*(n - center))) on
% n = 1..len: rises from 0 to 1 around center, with slope set by alpha.
n = (1 : len);
y = 1 ./ (1 + exp(-alpha*(n-center)));
end


