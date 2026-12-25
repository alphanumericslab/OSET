function [erps_rwa, erps_mean, erps_rwmd, erps_median, erps_var, stacked_targets] = erp_extractor_rwa(data, fs, target_indexes, erp_wlen, varargin)
% erp_extractor_rwa - Event-related potential (ERP) extraction by robust weighted synchronous averaging.
%
%   ERPs are small (a few uV) responses buried in the ongoing EEG; they are
%   recovered by aligning the trials on the event triggers and averaging
%   them (synchronous averaging), which attenuates the background EEG
%   assumed uncorrelated with the events. The plain mean gives the same
%   weight to every trial, so a few noisy or artifact-laden trials can
%   dominate it. Robust weighted averaging (RWA) weights each trial by the
%   inverse of its residual variance around the mean of the trials
%   (robust_weighted_average) [1]; the robust weighted median (RWMD) takes
%   the residuals around the median instead, which is less sensitive to
%   outlying trials. Processing steps:
%   1. Baseline removal per channel (baseline_filter): none, the mean
%      ('DC'), a moving median followed by a moving average ('MDMN',
%      baseline_wlen1 and baseline_wlen2 seconds), or a zero-phase
%      single-pole lowpass at hp_cuttoff Hz ('SINGLE-ORDER-IIR'); the
%      baseline is subtracted, i.e. the EEG is high-pass filtered.
%   2. Optional enhancement: a zero-phase filter (filtfilt of
%      enhancer_filt_b, enhancer_filt_a) and/or nonstationary component
%      analysis (NSCA): the multichannel EEG is projected onto its
%      nsca_max_components components of largest energy inside the ERP
%      windows (trigger to trigger + erp_wlen - 1) relative to the whole
%      record (nsca), which keeps the event-related subspace [2].
%   3. Stacking: the erp_wlen samples from each trigger, per channel and
%      trial, optionally offset-aligned (erp_vertical_offset_alignment: the
%      mean of the window, or of its first fraction, is subtracted).
%   4. Averaging over the trials: RWA, mean, RWMD, median and variance.
%
% Syntax:
%   [erps_rwa, erps_mean, erps_rwmd, erps_median, erps_var, stacked_targets] = erp_extractor_rwa(data, fs, target_indexes, erp_wlen)
%   [...] = erp_extractor_rwa(data, fs, target_indexes, erp_wlen, params)
%
% Inputs:
%   data: EEG, channels x samples (any amplitude unit, e.g. uV).
%   fs: Sampling frequency (Hz).
%   target_indexes: Sample indexes (1-based) of the event triggers; each ERP
%       window starts at its trigger.
%   erp_wlen: Length of the ERP window (samples).
%   params (optional): Struct of options; a missing or empty field takes
%       its default (displayed when verbose, except
%       erp_vertical_offset_fraction):
%       verbose: Display the defaults used. Default: true.
%       plot_results: Plot the signals and the ERPs of every channel.
%           Default: false.
%       plots_per_figure: Channels per figure of the signal plots. Default: 4.
%       baseline_filter: 'NONE', 'DC', 'MDMN' or 'SINGLE-ORDER-IIR'.
%           Default: 'DC'.
%       baseline_wlen1, baseline_wlen2: Moving median and moving average
%           window lengths of 'MDMN' (s). Defaults: 0.3 and 0.45.
%       hp_cuttoff: Cutoff frequency of 'SINGLE-ORDER-IIR' (Hz). Default: 0.5.
%       enhancer_filter: Apply the filter enhancer_filt_b, enhancer_filt_a
%           (both required then) forward and backward. Default: false.
%       enhancer_nsca: Apply the NSCA enhancement. Default: false.
%       nsca_max_components: Number of NSCA components kept. Default: 1.
%       erp_vertical_offset_alignment: 'NONE', 'ZERO-MEAN' (subtract the
%           mean of each trial's window) or 'ZERO-MEAN-FRACTION' (subtract
%           the mean of its first ceil(erp_vertical_offset_fraction*erp_wlen)
%           samples, a pre-response baseline). Default: 'NONE'.
%       erp_vertical_offset_fraction: Fraction of the window of
%           'ZERO-MEAN-FRACTION'. Default: 0.1.
%
% Outputs:
%   erps_rwa: Robust weighted average of the trials, channels x erp_wlen
%       (units of data).
%   erps_mean: Mean of the trials, channels x erp_wlen (units of data).
%   erps_rwmd: Robust weighted median of the trials, channels x erp_wlen
%       (units of data).
%   erps_median: Median of the trials, channels x erp_wlen (units of data).
%   erps_var: Variance of the trials (normalized by trials - 1; 0 for one
%       trial), channels x erp_wlen (squared units of data).
%   stacked_targets: Aligned trials, channels x trials x erp_wlen (units of
%       data).
%
% Requirements:
%   Signal Processing Toolbox, optional (filtfilt; via lp_filter_zero_phase): only for
%     baseline_filter 'SINGLE-ORDER-IIR' or enhancer_filter
%
% Notes:
%   - A window that runs past the end of the data is zero-padded, and the
%     zeros enter the averages of its last samples.
%   - The NSCA enhancement mixes the channels: the ERPs are then those of
%     the dominant event-related subspace, not of the individual channels.
%   - An unknown baseline_filter or erp_vertical_offset_alignment raises an
%     error.
%
% Example:
%   % ERPs of 8 EEG channels (fs = 256 Hz) at the stimulus samples stim_idx,
%   % 0.8-s windows, mean baseline removed, silent
%   prm = struct('verbose', false, 'baseline_filter', 'DC');
%   [erp_rwa, erp_mean] = erp_extractor_rwa(eeg, 256, stim_idx, round(0.8*256), prm);
%
% References:
%   [1] J. M. Leski, "Robust weighted averaging," IEEE Transactions on
%       Biomedical Engineering, vol. 49, no. 8, pp. 796-804, 2002.
%       https://doi.org/10.1109/TBME.2002.800757
%   [2] R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure
%       for subspace decomposition," IEEE Transactions on Signal Processing,
%       vol. 58, no. 4, pp. 2363-2374, 2010.
%       https://doi.org/10.1109/tsp.2009.2037353
%
% Revision History:
%   2019: First release.
%   2024: Added help and documentation.
%   2026: The default (verbose) call no longer fails on displaying the
%       logical defaults of plot_results and enhancer_nsca; an unknown
%       baseline_filter reports a clear error; a single trigger returns that
%       trial (its samples were taken as trials of one sample); a given
%       erp_vertical_offset_fraction is no longer overwritten by the default
%       0.1. Calls nsca (renamed from nonstationary_component_analysis; a
%       rank-deficient covariance is regularized, results unchanged
%       otherwise).
%
% Authors:
%   Reza Sameni, 2019-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% options: the given fields, and the defaults of the missing or empty ones (displayed when verbose)
if nargin > 4 && ~isempty(varargin{1})
    params = varargin{1};
else
    params = struct;
end

if ~isfield(params, 'verbose') || isempty(params.verbose)
    params.verbose = true;
end
if params.verbose, disp('displaying all default parameters in verbose mode; set params.verbose=false for silent mode'), end

if ~isfield(params, 'plot_results') || isempty(params.plot_results)
    params.plot_results = false;
    if params.verbose, disp(['params.plot_results = ', num2str(params.plot_results)]), end
end

if ~isfield(params, 'plots_per_figure') || isempty(params.plots_per_figure)
    params.plots_per_figure = 4;
    if params.verbose, disp(['params.plots_per_figure = ', num2str(params.plots_per_figure)]), end
end

if ~isfield(params, 'baseline_filter') || isempty(params.baseline_filter)
    params.baseline_filter = 'DC'; % 'NONE', 'DC', 'MDMN', 'SINGLE-ORDER-IIR'
    if params.verbose, disp(['params.baseline_filter = ', params.baseline_filter]), end
end

switch params.baseline_filter
    case 'MDMN'
        if ~isfield(params, 'baseline_wlen1') || isempty(params.baseline_wlen1)
            params.baseline_wlen1 = 0.3;
            if params.verbose, disp(['params.baseline_wlen1 = ', num2str(params.baseline_wlen1)]), end
        end

        if ~isfield(params, 'baseline_wlen2') || isempty(params.baseline_wlen2)
            params.baseline_wlen2 = 0.45;
            if params.verbose, disp(['params.baseline_wlen2 = ', num2str(params.baseline_wlen2)]), end
        end
        baseline_wlen1 = round(params.baseline_wlen1*fs); % convert into samples
        baseline_wlen2 = round(params.baseline_wlen2*fs); % convert into samples
    case 'SINGLE-ORDER-IIR'
        if ~isfield(params, 'hp_cuttoff') || isempty(params.hp_cuttoff)
            params.hp_cuttoff = 0.5;
            if params.verbose, disp(['params.hp_cuttoff = ', num2str(params.hp_cuttoff)]), end
        end
end

if ~isfield(params, 'enhancer_filter') || isempty(params.enhancer_filter)
    params.enhancer_filter = false;
    if params.verbose, disp(['params.enhancer_filter = ', num2str(params.enhancer_filter)]), end
end

if params.enhancer_filter
    if ~isfield(params, 'enhancer_filt_b') || isempty(params.enhancer_filt_b)
        error('params.enhancer_filt_b is required when params.enhancer_filter is true')
    end
    if ~isfield(params, 'enhancer_filt_a') || isempty(params.enhancer_filt_a)
        error('params.enhancer_filt_a is required when params.enhancer_filter is true')
    end
end

if ~isfield(params, 'enhancer_nsca') || isempty(params.enhancer_nsca)
    params.enhancer_nsca = false;
    if params.verbose, disp(['params.enhancer_nsca = ', num2str(params.enhancer_nsca)]), end
end

if params.enhancer_nsca
    if ~isfield(params, 'nsca_max_components') || isempty(params.nsca_max_components)
        params.nsca_max_components = 1;
        if params.verbose, disp(['params.nsca_max_components = ', num2str(params.nsca_max_components)]), end
    end
end

if ~isfield(params, 'erp_vertical_offset_alignment') || isempty(params.erp_vertical_offset_alignment)
    params.erp_vertical_offset_alignment = 'NONE'; % 'NONE', 'ZERO-MEAN', 'ZERO-MEAN-FRACTION'
    if params.verbose, disp(['params.erp_vertical_offset_alignment = ', params.erp_vertical_offset_alignment]), end
end

if isequal(params.erp_vertical_offset_alignment , 'ZERO-MEAN-FRACTION') && ...
        (~isfield(params, 'erp_vertical_offset_fraction') || isempty(params.erp_vertical_offset_fraction))
    params.erp_vertical_offset_fraction = 0.1;
end

num_ch = size(data, 1); % number of channels
sig_len = size(data, 2); % time length

% baseline (low-frequency trend) of every channel, subtracted from the data
switch params.baseline_filter
    case 'NONE'
        baseline = zeros(size(data));
    case 'DC' % mean only
        baseline = repmat(mean(data, 2), 1, size(data, 2));
    case 'MDMN' % two-step moving median and moving average filters
        bl = baseline_sliding_window(data, baseline_wlen1, 'md');
        baseline = baseline_sliding_window(bl, baseline_wlen2, 'mn');
    case 'SINGLE-ORDER-IIR' % single-pole forward-backward IIR filter
        baseline = lp_filter_zero_phase(data, params.hp_cuttoff/fs);
    otherwise
        error('Undefined baseline filter %s', params.baseline_filter);
end
data_detrended = data - baseline;

% optional zero-phase enhancement filter
if params.enhancer_filter
    data_den = filtfilt(params.enhancer_filt_b, params.enhancer_filt_a, data_detrended')';
else
    data_den = data_detrended;
end

% optional NSCA enhancement: the components of largest energy inside the ERP windows (trigger to
% trigger + erp_wlen - 1, marked by a moving sum of the trigger pulses) relative to the whole
% record; the data are rebuilt from the first nsca_max_components of them
if params.enhancer_nsca
    spikes = zeros(1, sig_len);
    spikes(target_indexes) = 1;
    pulse = filter(ones(1, erp_wlen), 1, spikes);
    pulse = find(pulse > 0);
    [y, ~, A] = nsca(data_den, pulse, 1:sig_len);
    data_den = A(:, 1:params.nsca_max_components) * y(1:params.nsca_max_components, :);
end

% stack the ERP windows (channels x trials x erp_wlen); a window past the end of the data is
% zero-padded; optional removal of each window's offset
stacked_targets = zeros(num_ch, length(target_indexes), erp_wlen); % matrix of stacked ERPs
for tgt_indx = 1 : length(target_indexes)
    start = target_indexes(tgt_indx);
    segment = data_den(:, start : min(start + erp_wlen - 1, sig_len));
    switch params.erp_vertical_offset_alignment
        case 'NONE'
            mn = 0;
        case 'ZERO-MEAN'
            mn = mean(segment, 2);
        case 'ZERO-MEAN-FRACTION'
            mn = mean(segment(:, 1:ceil(params.erp_vertical_offset_fraction * erp_wlen)), 2);
        otherwise
            error('Undefined vertical offset alignment method');
    end
    stacked_targets(:, tgt_indx, 1 : size(segment, 2)) = segment - mn;
end

% trial statistics per channel: robust weighted average and median, mean, median, variance
erps_mean = zeros(num_ch, erp_wlen);
erps_median = zeros(num_ch, erp_wlen);
erps_var = zeros(num_ch, erp_wlen);
erps_rwa = zeros(num_ch, erp_wlen);
erps_rwmd = zeros(num_ch, erp_wlen);
for ch = 1 : num_ch
    block = reshape(stacked_targets(ch, :, :), length(target_indexes), erp_wlen); % trials x erp_wlen (also for one trial)
    [erps_rwa(ch, :), ~, erps_rwmd(ch, :)] = robust_weighted_average(block);
    erps_mean(ch, :) = mean(block, 1);
    erps_median(ch, :) = median(block, 1);
    erps_var(ch, :) = var(block, [], 1);
end

% signals before and after the baseline removal and enhancement, then the ERPs of every channel
if params.plot_results
    t = (0:sig_len-1)/fs;
    for i = 1:num_ch
        if mod(i, params.plots_per_figure) == 1 || params.plots_per_figure == 1
            figure;
        end
        subplot(params.plots_per_figure, 1, mod(i-1, params.plots_per_figure) + 1);
        plot(t, data(i,:),'b');
        hold on
        plot(t, data_detrended(i,:),'m');
        plot(t, baseline(i,:),'g');
        plot(t, data_den(i,:),'r');
        ylabel(num2str(i));
        grid;
        if mod(i, params.plots_per_figure) == 1 || params.plots_per_figure == 1
            title('Noisy vs. Denoised');
        end
        if mod(i,params.plots_per_figure) == 0 || params.plots_per_figure == 1
            xlabel('time(s)');
        end
    end

    tt = (0:erp_wlen-1)/fs;
    for i = 1:size(data, 1)
        figure
        hold on
        plot(tt, squeeze(stacked_targets(i, :, :))', 'color', [1, 0.6, 0.6]);
        h1 = plot(tt, erps_mean(i, :), 'k:', 'linewidth', 2);
        h2 = plot(tt, erps_median(i, :), 'k.-', 'linewidth', 2);
        h3 = plot(tt, erps_rwa(i, :), 'k--', 'linewidth', 2);
        h4 = plot(tt, erps_rwmd(i, :), 'k', 'linewidth', 2);
        grid
        legend([h1, h2, h3, h4], 'Mean', 'Median', 'RWA', 'RWMD');
        set(gca, 'fontsize', 16)
        title(['Channel ', num2str(i)]);
    end

end

