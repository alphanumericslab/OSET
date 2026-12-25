% example_channel_selection - Ranking of the channels of a multichannel ECG by
%   a combination of signal quality indexes (saturation, fetal-band energy,
%   power fluctuations, negentropy and zero crossings).
%
% Revision History:
%   2008: First release (testChannelSelection7)
%   2026: Renamed (snake_case); the sqi_* functions replace ChannelIndex0,
%       ChannelIndex1, ChannelIndex2, ChannelIndex4 and ChannelIndex5, and
%       the weighted vote is computed by sqi_rank_channels. The index
%       ChannelIndex6 (never computed in the 2008 code: it returned zeros)
%       has been merged into ChannelIndex8 (sqi_hr_deviation) and is left
%       out: the rank weights sum to 5.5 instead of 7.5. Python twin:
%       python/examples/sqi/example_channel_selection.py
%   2026: Renamed from test_channel_selection (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Ranking of the channels of a multichannel ECG by a combination of signal quality indexes
% In multichannel recordings, some channels are noisier or less informative than others, and
% signal quality indexes (SQIs) are used to rank them automatically. Each SQI measures one property
% of a good ECG channel; a weighted combination of their ranks gives the final ranking
% (`sqi_rank_channels`, which takes the list of SQI functions and their weights). This example
% uses:
%
% * saturation (`sqi_level_crossing`): the fraction of samples near the minimum or maximum of the
%   channel (saturated channels are ranked last);
% * fetal-band energy (`sqi_fetal_band_energy`): the percentage of the channel energy in the fetal ECG band (a fixed bandpass filter);
% * power fluctuations (`sqi_power_fluctuation`) in short (0.2 s) and long (3 s) windows;
% * negentropy (`sqi_negentropy`): non-Gaussianity, which is large for spiky ECG-like signals and
%   small for Gaussian noise;
% * zero crossings (`sqi_zero_crossing`): the rate of sign changes (high for noise).
%
% What to look for: the score of every channel (the weighted mean of its ranks minus one: 0 for a
% channel ranked first by every index) and the three selected channels; when three channels are
% corrupted (muscle artifact, clipping, electrode motion), they leave the selection (the clipped and
% the electrode-motion channels fall to the bottom of the ranking, the muscle-artifact channel to the
% middle), and the beat SNR, an independent quality measure, agrees with the score (a negative rank
% correlation: a lower score for a higher beat SNR). The selection is made once on
% the 10-s record (no sliding window). Try changing the weights of the ranks. The gallery notebooks
% `sqi/example_sqi_indexes`, `sqi/example_sqi_fetal_channels` and `sqi/example_sqi_signal_level`
% show the individual indexes.

clear
close all
clc

%% Data and preprocessing
% Ten seconds of a 15-lead ECG at 1 kHz: mean and baseline removal (lowpass at 0.7 Hz subtracted),
% lowpass filtering at 200 Hz, a 60 Hz notch filter and normalization to unit variance.
rec = load('ecg_0011.mat');
data = rec.data(:, 1:10000);
fs = rec.fs;

% preprocessing
x = data;
[L1, L2] = size(x);
x = x - mean(x, 2)*ones(1, L2);
x = x - lp_filter_zero_phase(x, .7/fs);
x = lp_filter_zero_phase(x, 200/fs);
[b, a] = scipy_iirnotch(60, 35, fs); % 60 Hz notch, quality factor 35 (= iirnotch(Wo, Wo/35), Wo = 60/(fs/2))
x = filter(b, a, x')';
for i = 1:L1
    x(i,:) = (x(i,:) - mean(x(i,:)))/std(x(i,:));
end

%% Signal quality indexes and ranking
% Six indexes per channel; the saturation index is computed on the raw data (before the
% preprocessing), the others on the preprocessed data. Each index ranks the channels (1: the best),
% in decreasing order of the index when a higher index is better, in increasing order when a lower
% index is better (power fluctuations in long windows, zero crossings). The saturation index is a
% pass/fail test: the channels with more than 30% of their samples close to their minimum or
% maximum get the worst rank. The score of a channel is the weighted mean of its ranks minus one
% (the fetal-band energy has the largest weight), and the channels are ranked by increasing score.
% saturation index of the raw data (percent of samples between 0.95 max and max, plus between min
% and 0.95 min)
ind0 = sqi_level_crossing(data, .95*max(data,[],2), max(data,[],2)) ... % upwards saturation
    + sqi_level_crossing(data, min(data,[],2), .95*min(data,[],2)); % downwards saturation
% the SQI functions, their extra arguments (windows of 0.2 s and 3 s, in samples) and weights
sqis = struct( ...
    'name', {@(~) ind0, 'sqi_fetal_band_energy', 'sqi_power_fluctuation', 'sqi_power_fluctuation', 'sqi_negentropy', 'sqi_zero_crossing'}, ...
    'args', {{}, {fs}, {.2*fs}, {3*fs}, {}, {}}, ...
    'weight', {1, 2, 1, 0.5, 0.5, 0.5}, ...
    'better', {'', 'higher', 'higher', 'lower', 'higher', 'lower'}, ...
    'threshold', {30, [], [], [], [], []}, ... % saturated channels: more than 30% (percent)
    'threshold_side', {'above', '', '', '', '', ''});
[I, score, details] = sqi_rank_channels(x, sqis);
ind = details.index; % index of each channel (columns: the six SQIs)
rank = details.rank; % rank of each channel for each SQI (1: the best)

%% Results
% The three channels with the lowest score are taken as the selected channels (k = 3, a choice of
% the example: `sqi_rank_channels` returns the full ranking, and the caller sets the cut).
LEAD_NAMES = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'vx', 'vy', 'vz'};
k_sel = 3;
t = (0 : L2 - 1) / fs;
I_r = I(:)'; score_r = score(:)'; % row vectors of the ranking and the scores

% **Figure 1.** The 15 preprocessed channels (unit variance, same scale) over 3 s, with the score and
% rank of each channel above its panel; the three selected channels in red.
show_channels(x, I_r, score_r, t, k_sel, LEAD_NAMES, 'Channel selection on the original record (red: the 3 selected channels)', []);
fprintf('selected channels: %s\n', strjoin(arrayfun(@(c) sprintf('%d (%s)', c, LEAD_NAMES{c}), I_r(1 : k_sel), 'UniformOutput', false), ', '));

%% A record with corrupted channels
% All the leads of this record are of good quality, so their ranking mostly orders good channels. To
% make the point, three channels are corrupted before the same preprocessing and ranking: lead II
% gets real muscle artifact (NSTDB, `biosignal_noise_gen` mode 2) at 0 dB SNR, lead V2 is clipped at
% its 20th and 80th percentiles (a saturated amplifier), and lead V6 gets real electrode motion
% (mode 3) at -5 dB SNR.
corrupted = [2, 8, 12]; % leads II, V2 and V6 (Python 1, 7, 11)
data_c = data;
data_c(2, :) = data(2, :) + reshape(biosignal_noise_gen(2, var(data(2, :)), 0, L2, fs, 1), 1, []); % muscle artifact, 0 dB
v = sort(data(8, :));
data_c(8, :) = min(max(data(8, :), v(round(0.2 * L2))), v(round(0.8 * L2))); % clipped at 20th/80th percentiles
data_c(12, :) = data(12, :) + reshape(biosignal_noise_gen(3, var(data(12, :)), -5, L2, fs, 1), 1, []); % electrode motion, -5 dB
[I_c, score_c, x_c] = rank_record(data_c, fs, b, a, sqis);
fprintf('selected channels (corrupted record): %s\n', strjoin(arrayfun(@(c) sprintf('%d (%s)', c, LEAD_NAMES{c}), I_c(1 : k_sel), 'UniformOutput', false), ', '));
fprintf('ranks of the corrupted channels: %s\n', strjoin(arrayfun(@(c) sprintf('%s %d', LEAD_NAMES{c}, find(I_c == c)), corrupted, 'UniformOutput', false), ', '));

% **Figure 2.** The corrupted record (same layout as Figure 1).
show_channels(x_c, I_c, score_c, t, k_sel, LEAD_NAMES, 'Channel selection with three corrupted channels (red: the 3 selected)', corrupted);

% **Figure 3.** The score of every channel, original and corrupted record; the dashed lines are the
% top-3 cuts (the third lowest score of each record). The corrupted channels get the highest
% (worst) scores.
ch = 1 : L1;
ss = sort(score_r); ss_c = sort(score_c);
figure('Position', [50 50 1400 500]);
hb = bar(ch, [score_r; score_c]');
hold on
yline(ss(k_sel), '--', 'Color', hb(1).FaceColor);
yline(ss_c(k_sel), '--', 'Color', hb(2).FaceColor);
xticks(ch); xticklabels(arrayfun(@(c) sprintf('%d %s', c, LEAD_NAMES{c}), ch, 'UniformOutput', false));
xlabel('Channel');
ylabel('Score (weighted mean rank - 1)');
title('Selection scores (lower is better)');
legend('Original record', 'Corrupted record', 'Top-3 cut, original', 'Top-3 cut, corrupted', 'Location', 'northeastoutside');
grid on

%% Is the choice right? An independent check
% The beat SNR (`sqi_beat_snr`, dB: the power of the mean beat over the power of the beat-to-beat
% deviations) is not one of the ranking indexes. It is computed on every channel of the corrupted
% record at the R-peaks detected by `peak_det_likelihood` on all the channels of the original record
% (a multichannel consensus), and compared with the score by the Spearman rank correlation
% (negative when a lower, better score goes with a higher beat SNR).
peaks_ref = find(peak_det_likelihood(x, fs));
[snr_c, n_b] = sqi_beat_snr(x_c, peaks_ref, fs);
snr_c = snr_c(:)';
rho = corrcoef(ranks_of(score_c), ranks_of(snr_c));
rho = rho(1, 2);
fprintf('beat SNR from %d beats; Spearman correlation between the score and the beat SNR: %.2f\n', n_b, rho);
fprintf('beat SNR: selected channels %.1f dB (mean), corrupted channels %.1f dB (mean)\n', ...
    mean(snr_c(I_c(1 : k_sel))), mean(snr_c(corrupted)));

% **Figure 4.** Two seconds of the best-ranked channel and of the corrupted channel with the worst
% rank, on the same scale (top), and the beat SNR of every channel of the corrupted record, the
% selected channels in red (bottom).
[~, w] = max(arrayfun(@(c) find(I_c == c), corrupted));
worst = corrupted(w);
win = t >= 3 & t < 5;
figure('Position', [50 50 1400 800]);
subplot(2, 1, 1);
plot(t(win), x_c(I_c(1), win), 'Color', [0.84 0.15 0.16]);
hold on
plot(t(win), x_c(worst, win), 'Color', [0.5 0.5 0.5]);
xlabel('Time (s)');
ylabel({'Normalized amplitude', '(unit variance)'});
title('Selected vs rejected channel (same scale)');
legend(sprintf('Best ranked: %d (%s)', I_c(1), LEAD_NAMES{I_c(1)}), ...
    sprintf('Rejected: %d (%s), rank %d', worst, LEAD_NAMES{worst}, find(I_c == worst)), 'Location', 'northeastoutside');
grid on
subplot(2, 1, 2);
hb = bar(ch, snr_c, 'FaceColor', 'flat');
hb.CData = repmat([0.65 0.65 0.65], L1, 1);
hb.CData(I_c(1 : k_sel), :) = repmat([0.84 0.15 0.16], k_sel, 1);
xticks(ch); xticklabels(arrayfun(@(c) sprintf('%d %s', c, LEAD_NAMES{c}), ch, 'UniformOutput', false));
xlabel('Channel');
ylabel('Beat SNR (dB)');
title(sprintf('Beat SNR of the corrupted record (red: selected; Spearman score-SNR %.2f)', rho));
grid on

function show_channels(x, I, score, t, k_sel, names, ttl, marked)
% All channels in a 3-s window, the k_sel selected ones coloured, with score and rank per row.
win = t >= 2 & t < 5;
L1 = size(x, 1);
order = zeros(1, L1);
order(I) = 1 : L1; % rank of every channel
ylims = [min(min(x(:, win))), max(max(x(:, win)))];
figure('Position', [50 50 1400 1200]);
for ch = 1 : L1
    ax = subplot(5, 3, 3 * mod(ch - 1, 5) + 1 + floor((ch - 1) / 5)); % channels 1-5, 6-10 and 11-15 in the three columns
    sel = order(ch) <= k_sel;
    if sel, col = [0.84 0.15 0.16]; lw = 1.2; else, col = [0.65 0.65 0.65]; lw = 0.8; end
    plot(t(win), x(ch, win), 'Color', col, 'LineWidth', lw);
    ylim(ylims); grid on
    if ismember(ch, marked), tag = ' (corrupted)'; else, tag = ''; end
    if sel, tcol = col; else, tcol = 'k'; end
    title(sprintf('%d (%s): score %.2f, rank %d%s', ch, names{ch}, score(ch), order(ch), tag), 'FontSize', 10, ...
        'Color', tcol, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.01 0]);
    if ch <= 5, ylabel({'Amplitude', '(unit variance)'}); end
    if mod(ch, 5) == 0, xlabel('Time (s)'); end
end
sgtitle(ttl);
end

function [I, score, x] = rank_record(data, fs, b, a, sqis)
% Preprocessing, SQIs and ranking of a record, as above: (I, score, preprocessed data).
L2 = size(data, 2);
x = data - mean(data, 2) * ones(1, L2);
x = x - lp_filter_zero_phase(x, .7 / fs);
x = lp_filter_zero_phase(x, 200 / fs);
x = filter(b, a, x')';
x = (x - mean(x, 2)) ./ std(x, 0, 2);
sat = sqi_level_crossing(data, .95 * max(data, [], 2), max(data, [], 2)) ...
    + sqi_level_crossing(data, min(data, [], 2), .95 * min(data, [], 2));
sqis(1).name = @(~) sat;
[I, score] = sqi_rank_channels(x, sqis);
I = I(:)'; score = score(:)'; % row vectors of the ranking and the scores
end

function r = ranks_of(v)
% Average ranks of the values of v (ties share their mean rank).
r = arrayfun(@(u) sum(v < u) + (sum(v == u) + 1) / 2, v);
end
