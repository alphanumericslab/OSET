% example_erp_extractor_rwa - Event-related potentials of target and non-target
%   trials by robust weighted averaging.
%
% Revision History:
%   2019: First release.
%   2024: Documentation update.
%   2026: Narrated example: power-line notch (f_line) and ERP lowpass
%       (f_lowpass) preprocessing, the whole sample record, trials from -200
%       to +800 ms with a pre-stimulus baseline, single-trial image, RWA
%       weights, P300 per channel. The private EDF case study was removed.
%       Python twin: python/examples/eeg/example_erp_extractor_rwa.py
%   2026: Renamed from test_erp_extractor_rwa (the test_ prefix is reserved for the unit tests).
%
% Reference:
%   J. M. Leski, "Robust weighted averaging," IEEE Transactions on
%   Biomedical Engineering, 49(8):796-804, 2002, doi:10.1109/TBME.2002.800757.
%
% Reza Sameni, 2019-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Event-related potentials of target and non-target trials by robust weighted averaging
% Event-related potentials (ERPs) are the small, stimulus-locked responses of the brain (a few
% microvolts), buried in the ongoing EEG (tens of microvolts). They are estimated by synchronous
% averaging: the EEG is cut into trials that start at each stimulus, and the trials are averaged, so
% that the activity that is not locked to the stimuli averages out. The plain mean gives the same
% weight to every trial and is optimal only when all trials are equally noisy. In practice a few
% trials carry movement, blink or electrode artifacts, and one such trial can dominate the mean.
% `erp_extractor_rwa` returns several estimates of each channel's ERP:
%
% * the mean and the median of the trials;
% * the robust weighted average (RWA) of Leski (2002): each trial $x_k(t)$ gets the weight
%   $w_k \propto 1/\sigma_k^2$, where $\sigma_k^2$ is the variance over time of its residual around
%   the mean of the trials, so the noisy trials count less;
% * the robust weighted median (RWMD): the same weighting with the residuals taken around the median
%   of the trials, which an outlying trial cannot pull.
%
% This example applies them to a P300 recording (an oddball experiment: rare target stimuli among
% frequent non-target ones). The P300 is a positive wave about 250 to 500 ms after a target
% stimulus, absent (or much smaller) after the non-targets.
%
% What to look for: one trial of very large amplitude ruins the mean of the target trials, while
% the RWA and the RWMD, which give it a negligible weight, show the ERPs; the target-minus-non-target
% difference in the P300 window is positive on some channels and negative on others (its sign depends
% on the electrode position relative to the reference, which are not documented for this record). Try
% the first 110 s only (fewer trials, no large artifact), or a lower `f_lowpass`.

clear
close all
clc

%% Data and preprocessing
% The whole P300 recording (16 EEG channels, 512 Hz, 262 s) with the sample indexes of the 80 target
% and 400 non-target stimuli. The amplitude units of the record are not documented: its background
% EEG is of the order of $30 \cdot 10^{-6}$ and its ERPs of a few $10^{-6}$ (the magnitudes of an
% EEG stored in volts), so the amplitudes are plotted in $10^{-6}$ record units.
%
% Two filters prepare the data, both zero phase so that the ERP latencies are not shifted:
%
% * a notch at the power-line frequency `f_line` (50 Hz in Europe, Asia, Africa and Oceania, 60 Hz
%   in the Americas); this record has a 50 Hz line and nothing at 60 Hz;
% * a lowpass at `f_lowpass` = 30 Hz (a fourth-order zero-phase Butterworth,
%   `lp_filter_zero_phase_2nd`): the ERP components have their energy below about 20 Hz, and
%   the cut removes the muscle activity and what remains of the line.
%
% The baseline (drift) is removed by `erp_extractor_rwa` (a 0.1 Hz highpass, the usual ERP highpass,
% which keeps the slow P300 wave).
rec = load('eeg_0004.mat'); % Sample ERP data provided by Dr. Marco Congedo
fs = rec.fs;
x = rec.data(1:16, :);
target_indexes = find(rec.data(17, :) == 33285); % target stimuli
nontarget_indexes = find(rec.data(17, :) == 33286); % non-target stimuli
f_line = 50.0;    % power-line frequency (Hz): 50 Hz (Europe, Asia, Africa, Oceania) or 60 Hz (Americas)
q_notch = 30.0;   % quality factor of the notch: -3 dB bandwidth f_line / q_notch = 1.7 Hz
f_lowpass = 30.0; % ERP lowpass cutoff (Hz)
x = x - mean(x, 2);
x = notch_filter_iir(x, fs, f_line, 'q', q_notch);
x = lp_filter_zero_phase_2nd(x, f_lowpass / fs);
scale = 1e6; % amplitudes plotted in 1e-6 record units

%% The input of the extractor
% Four seconds of one channel with the stimulus times: the stimuli come every 0.2 to 0.9 s, so the
% trials overlap and the response to one stimulus runs into the next trials. Only the averaging over
% many trials separates the response to the targets from that to the non-targets.
t = (0 : size(x, 2) - 1) / fs;
ch_view = 1;        % channel of the excerpt
t0 = 20.0; t1 = 24.0; % excerpt (s)
I = t >= t0 & t < t1;
figure('Units', 'inches', 'Position', [1 1 14 3.5]);
hold on
H = plot(t(I), scale * (x(ch_view, I) - mean(x(ch_view, I))), 'k', 'linewidth', 0.8);
lgnd = {sprintf('EEG channel %d', ch_view)};
idxs = {target_indexes, nontarget_indexes}; cols = {'r', 'b'}; lbls = {'target stimulus', 'non-target stimulus'};
for g = 1 : 2
    s = t(idxs{g}); s = s(s >= t0 & s < t1);
    for k = 1 : numel(s)
        h = xline(s(k), 'color', cols{g}, 'linewidth', 1.5);
        if k == 1, H = [H, h]; lgnd = [lgnd, lbls(g)]; end %#ok<AGROW>
    end
end
xlabel('Time (s)'); ylabel('Amplitude (10^{-6} record units)');
title(sprintf('Preprocessed EEG, excerpt mean removed (notch %g Hz, lowpass %g Hz) and the stimuli', f_line, f_lowpass));
legend(H, lgnd, 'Location', 'eastoutside');
grid on; box on

%% ERP extraction
% Each trial runs from 200 ms before to 800 ms after its stimulus (the trigger indexes are moved
% 200 ms earlier), and the mean of its 200 ms pre-stimulus part is subtracted (offset alignment on
% the first `pre / erp_wlen` = 20% of the window): the usual pre-stimulus baseline correction. The
% P300 amplitude of a channel is the mean of its RWA difference wave (target minus non-target) over
% 250-500 ms; the channel of largest positive P300 is used below.
pre = round(0.2 * fs);      % pre-stimulus part of the trials (samples)
erp_wlen = round(1.0 * fs); % trial length: -200 ms to +800 ms
params = struct('verbose', false, 'plot_results', false, 'baseline_filter', 'SINGLE-ORDER-IIR', 'hp_cuttoff', 0.1, ...
    'enhancer_filter', false, 'enhancer_nsca', false, ...
    'erp_vertical_offset_alignment', 'ZERO-MEAN-FRACTION', 'erp_vertical_offset_fraction', pre / erp_wlen);
[erps_rwa_target, erps_mean_target, erps_rwmd_target, erps_median_target, erps_var_target, stacked_targets] = erp_extractor_rwa(x, fs, target_indexes - pre, erp_wlen, params);
[erps_rwa_nontarget, erps_mean_nontarget, erps_rwmd_nontarget, erps_median_nontarget, erps_var_nontarget, stacked_nontargets] = erp_extractor_rwa(x, fs, nontarget_indexes - pre, erp_wlen, params);
tt = 1000 * ((0 : erp_wlen - 1) - pre) / fs; % time relative to the stimulus (ms)
p300_win = [250.0, 500.0];                     % P300 window (ms)
J = tt >= p300_win(1) & tt <= p300_win(2);
p300 = mean(erps_rwa_target(:, J) - erps_rwa_nontarget(:, J), 2); % P300 amplitude per channel (RWA, target - non-target)
[~, order] = sort(-p300);  % from the largest positive to the largest negative P300
ch = order(1);             % the channel of largest positive P300
fprintf('%d target and %d non-target trials; P300 from %.1f (channel %d) to %.1f (channel %d) 1e-6 record units\n', ...
    size(stacked_targets, 2), size(stacked_nontargets, 2), min(p300) * scale, order(end), max(p300) * scale, ch);

%% Single trials and their averages
% The RWA weight of trial $k$ is $w_k = (1/\sigma_k^2) / \sum_j (1/\sigma_j^2)$, with $\sigma_k^2$ the
% variance of the trial's residual around the mean of the trials (computed here from the stacked
% trials, as `robust_weighted_average` does). The image shows the target trials of the channel of
% largest P300, sorted by weight (largest weight at the top; colour scale clipped at the 95th
% percentile of the amplitudes, so that the artifact trial saturates), and below it the three averages.
X = squeeze(stacked_targets(ch, :, :));  % trials x samples
s2 = var(X - mean(X, 1), [], 2);         % residual variance of each trial
w = (1 ./ s2) / sum(1 ./ s2);            % RWA weights (sum to 1)
peak = max(abs(X), [], 2);               % peak amplitude of each trial
[~, k_art] = max(peak);                  % trial of largest amplitude
fprintf('trial %d (stimulus at %.1f s): peak %.0f, median trial peak %.0f (1e-6 record units); RWA weight %.1e (uniform weight 1/K = %.1e)\n', ...
    k_art, t(target_indexes(k_art)), peak(k_art) * scale, median(peak) * scale, w(k_art), 1 / numel(w));
[~, srt] = sort(-w);
clim = prctile(abs(X(:)), 95) * scale;
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(5, 1, 'TileSpacing', 'compact');
ax1 = nexttile([3 1]);
imagesc(tt, 1 : numel(w), scale * X(srt, :), [-clim, clim]);
colormap(ax1, redblue_map());
cb = colorbar('eastoutside'); cb.Label.String = '10^{-6} record units';
ylabel('Trial (sorted by RWA weight)');
title(sprintf('Target trials of channel %d', ch));
ax2 = nexttile([2 1]);
hold on
ylim_ = 4 * max(abs(scale * erps_rwa_target(ch, :)));
patch([p300_win, fliplr(p300_win)], [-ylim_, -ylim_, ylim_, ylim_], 0.9 * [1 1 1], 'EdgeColor', 'none');
plot(tt, scale * erps_mean_target(ch, :), 'k:', 'linewidth', 2);
plot(tt, scale * erps_rwmd_target(ch, :), 'g', 'linewidth', 2);
plot(tt, scale * erps_rwa_target(ch, :), 'r--', 'linewidth', 2);
ylim([-ylim_, ylim_]);
xlabel('Time after the stimulus (ms)'); ylabel('10^{-6} record units');
title('Averages of the target trials (the mean follows the artifact trial)');
legend('P300 window', 'mean', 'RWMD', 'RWA', 'Location', 'eastoutside');
grid on; box on
linkaxes([ax1, ax2], 'x'); xlim([tt(1), tt(end)]);

%% Which trials are down-weighted
% The weight of each target trial against its peak amplitude: the weights fall as the inverse of the
% trial power, so the trials with artifacts get weights far below the uniform weight $1/K$ of the
% mean.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
loglog(scale * peak, w, 'ko');
hold on
yline(1 / numel(w), 'b--');
loglog(scale * peak(k_art), w(k_art), 'r*', 'markersize', 14);
xlabel('Peak amplitude of the trial (10^{-6} record units)'); ylabel('RWA weight');
title(sprintf('RWA weights of the target trials, channel %d', ch));
legend('target trials', 'uniform weight 1/K (mean)', sprintf('trial %d', k_art), 'Location', 'eastoutside');
grid on; box on

%% Target and non-target ERPs
% The RWA and the RWMD of the targets (red) and of the non-targets (blue) on the two channels of
% largest positive and the two of largest negative P300 (the electrode positions of the record are
% not documented). The two robust estimates are close (they part where a few trials differ from the
% others); in the shaded P300 window the target ERP rises above the non-target ERP on the first two
% channels and falls below it on the last two.
show = [order(1 : 2); order(end - 1 : end)];
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
ylim_ = 1.1 * max(max(abs(scale * [erps_rwa_target(show, :), erps_rwmd_target(show, :), erps_rwa_nontarget(show, :), erps_rwmd_nontarget(show, :)])));
for i = 1 : 4
    c = show(i);
    nexttile;
    hold on
    patch([p300_win, fliplr(p300_win)], [-ylim_, -ylim_, ylim_, ylim_], 0.9 * [1 1 1], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(tt, scale * erps_rwa_target(c, :), 'r', 'linewidth', 2);
    plot(tt, scale * erps_rwmd_target(c, :), 'r--', 'linewidth', 1.2);
    plot(tt, scale * erps_rwa_nontarget(c, :), 'b', 'linewidth', 2);
    plot(tt, scale * erps_rwmd_nontarget(c, :), 'b--', 'linewidth', 1.2);
    ylim([-ylim_, ylim_]);
    title(sprintf('Channel %d', c));
    if i > 2, xlabel('Time after the stimulus (ms)'); end
    if mod(i, 2) == 1, ylabel('10^{-6} record units'); end
    if i == 1, lgd = legend('target, RWA', 'target, RWMD', 'non-target, RWA', 'non-target, RWMD'); lgd.Layout.Tile = 'east'; end
    grid on; box on
end
title(tl, 'Robust ERPs of the target and non-target stimuli (shaded: P300 window)');

%% P300 amplitude per channel
% The mean of the RWA difference wave (target minus non-target) over the P300 window, per channel:
% how the response to the targets is distributed over the electrodes.
figure('Units', 'inches', 'Position', [1 1 14 3.8]);
bar(1 : numel(p300), scale * p300, 'FaceColor', 0.4 * [1 1 1]);
xticks(1 : numel(p300));
xlabel('Channel'); ylabel('10^{-6} record units');
title(sprintf('P300 amplitude: RWA target minus non-target, mean over %g-%g ms', p300_win(1), p300_win(2)));
grid on; box on

function cmap = redblue_map()
% blue-white-red colour map (as matplotlib's RdBu_r)
n = 128;
r = [linspace(0, 1, n), ones(1, n)]';
g = [linspace(0, 1, n), linspace(1, 0, n)]';
b = [ones(1, n), linspace(1, 0, n)]';
cmap = [r, g, b];
end
