% example_sqi_indexes - Channel quality indexes of a multichannel fetal ECG
%   recording, and the channel rankings they give.
%
%   Non-Gaussianity, zero crossings, power fluctuations and power-envelope
%   level crossings, pseudo-periodicity and beat shape variability,
%   saturation, and three fetal QRS matched filters, on the DaISy recording.
%
% Revision History:
%   2026: First release. Python twin: python/examples/sqi/example_sqi_indexes.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Channel quality indexes of a multichannel fetal ECG recording
% A signal quality index (SQI) is a number per channel that rates how ECG-like (or how clean) the channel is.
% With several channels, ranking them by an SQI selects the best ones for further processing. The indexes shown
% here look at different properties of the signal:
%
% - non-Gaussianity (sqi_negentropy): the ECG is spiky, noise is closer to Gaussian;
% - zero crossings (sqi_zero_crossing): broadband noise crosses zero far more often than an ECG;
% - power fluctuations (sqi_power_fluctuation) and power-envelope level crossings
%   (sqi_power_level_crossing): a clean ECG has a regular local power, about two crossings per beat;
% - pseudo-periodicity (sqi_pseudo_periodicity) and beat shape variability (sqi_beat_shape_variability):
%   the beats of a clean ECG repeat at the heart rate with the same shape;
% - saturation (sqi_saturation_detector): clipped channels have long runs at their extreme values;
% - three QRS-like matched filters (sqi_multi_matched_filter): how well the fetal QRS complexes stand out of
%   the background and repeat from beat to beat, in the abdominal channels.
%
% The data are the DaISy recording (fetal_ecg_0001): 8 channels, 10 s at 250 Hz, channels 1-5 abdominal (the
% fetal ECG is visible, under the stronger maternal ECG) and 6-8 thoracic (maternal ECG only).
%
% A second part degrades one clean channel in known ways (white noise at several SNRs, baseline wander, a flat
% stretch, spikes, clipping) and shows what moves each index, with a summary table of index x condition.
%
% What to look for: the maternal indexes (pseudo-periodicity, beat shape) rank the thoracic channels 6-8 first;
% among the abdominal channels, the fetal matched filters pick the one where the fetal QRS complexes
% stand out best. On the degraded copies, no index sees every artefact, and some react to an artefact as if
% the channel were cleaner (the negentropy to spikes, the zero crossings to wander and spikes). Try another
% rough heart rate (e.g. the fetal 2.2 Hz in sqi_pseudo_periodicity) and see how the ranking changes.

clear
close all
clc
% Colours (RGB), the same in the Python twin
c_maternal = [1.000 0.498 0.055]; % maternal R-peaks
c_abd = [0.122 0.467 0.706];      % abdominal channels, degraded copies
c_thor = [0.498 0.498 0.498];     % thoracic channels, the clean channel
c_red = [0.839 0.153 0.157];      % an index rising, matched-filter peaks

%% Data
% The DaISy recording (8 channels, 250 Hz; amplitude units not documented, the indexes do not depend on
% them). The baseline wander, estimated by a zero-phase lowpass filter with a 1 Hz cut-off (below the
% heart rates), is removed.
rec = load('fetal_ecg_0001.mat');
fs = rec.fs;
x = rec.data - lp_filter_zero_phase(rec.data, 1.0/fs);
fprintf('%d channels, %d samples, fs = %g Hz\n', size(x, 1), size(x, 2), fs);

%% Indexes of the whole signal
% The window of the power indexes is 0.2 s (shorter than a beat, so that each QRS complex shows in the power
% envelope) and the crossing level of sqi_power_level_crossing is 30 % of the largest envelope value. The
% maternal heart rate, about 1.3 Hz (78 bpm), is the rough rate of the periodicity indexes. Each index
% returns the channel ranking, best first (channel numbers 1 to 8 in both languages).
w_power = round(0.2*fs); % power window: 0.2 s, shorter than a beat (samples)
level = 0.3;             % crossing level of the power envelope, a fraction of its maximum
f_maternal = 1.3;        % rough maternal heart rate (Hz)
names = {'sqi_negentropy', 'sqi_zero_crossing', 'sqi_power_fluctuation', 'sqi_power_level_crossing', ...
    'sqi_pseudo_periodicity', 'sqi_beat_shape_variability', 'sqi_saturation_detector'};
[index, rank] = all_indexes(x, w_power, level, f_maternal, fs);
for k = 1 : 7
    fprintf('%-28s ranking: %s\n', names{k}, strtrim(sprintf('%d ', rank{k})));
end
index_pp = index{5};
fprintf('pseudo-periodicity index: %s\n', strtrim(sprintf('%.3f ', index_pp)));

%%
% The figure shows the first 5 s of the eight channels, one row each, with the maternal R-peaks (orange,
% detected by peak_det_local_search on the thoracic channel 8 at 1.3 Hz) and the pseudo-periodicity index
% of each channel written on its row.
t = (0 : size(x, 2) - 1)/fs;
shown = t < 5.0; % the first 5 s, so that the individual beats can be seen
[~, m_idx] = peak_det_local_search(x(8, :), f_maternal/fs, 1); % maternal R-peaks (1-based)
m_idx = m_idx(:)';
figure('Position', [50 50 1400 1800]);
tiledlayout(size(x, 1), 1, 'TileSpacing', 'compact');
for i = 1 : size(x, 1)
    nexttile
    if i <= 5, color = c_abd; kind = 'abd'; else, color = c_thor; kind = 'thor'; end
    plot(t(shown), x(i, shown), 'Color', color, 'LineWidth', 0.9);
    hold on
    lo = min(x(i, shown)); hi = max(x(i, shown));
    for j = m_idx(t(m_idx) < 5.0)
        hm = plot(t(j)*[1 1], [lo hi], '-', 'Color', [c_maternal 0.7], 'LineWidth', 1.2);
    end
    ylabel(sprintf('ch %d\n(%s)', i, kind), 'Rotation', 0, 'HorizontalAlignment', 'right');
    set(gca, 'YTick', []);
    xlim([0 5.0]);
    text(1.005, 0.5, sprintf('%.3f', index_pp(i)), 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
    if i == 1
        title('Pseudo-periodicity at the maternal rate (index on the right of each row)', 'FontWeight', 'normal');
        legend(hm, 'maternal R-peaks', 'Location', 'northoutside');
    end
    if i < size(x, 1), set(gca, 'XTickLabel', []); end
end
xlabel('time (s)');
% Figure: the channels (blue: abdominal; grey: thoracic) with the maternal R-peaks. What to look for: the
% thoracic channels 6-8, where the maternal ECG is clean and repeats at the orange lines, have the highest
% pseudo-periodicity (0.97 to 0.98); the abdominal channels mix the maternal and the faster, smaller fetal
% beats, and channels 1 and 4, where the fetal ECG and the noise are largest relative to the maternal
% beats, have the lowest.

%% What each index responds to
% To see what moves each index, one clean channel (the thoracic channel 8: maternal ECG only, rms about 124
% record units) is degraded in known ways, one copy per condition:
%
% - white noise (uniform, from the MATLAB-compatible generator seeded as rng(0)) at SNRs of 30, 20, 10, 5, 0
%   and -5 dB (noise power relative to the power of the clean channel);
% - baseline wander: a 0.3 Hz sinusoid (a breathing rate) as large as the largest R wave;
% - a flat lead: the channel set to zero from 4 to 7 s;
% - spikes: 20 one-sample spikes (two per second on average) three times as large as the largest R wave, at
%   random times;
% - clipping: the channel clipped at half its largest absolute value (an amplifier saturating).
%
% All the copies are rows of one matrix, so each index is computed on them in one call, with the settings of
% the first part.
clean = x(8, :);
n = numel(clean);
p_clean = var(clean, 1);        % power of the clean channel (record units squared)
r_max = max(abs(clean));        % largest R wave (record units)
snrs = [30.0 20.0 10.0 5.0 0.0 -5.0]; % noise SNRs (dB)
wander_hz = 0.3;                % baseline wander frequency (Hz): a breathing rate
flat_from = 4.0; flat_to = 7.0; % flat lead (s)
n_spikes = 20; spike_gain = 3.0; % number of spikes; their height, in largest R waves
clip_at = 0.5;                  % clipping level, a fraction of the largest absolute value
rng(0);
unit_noise = sqrt(12.0)*(rand(1, n) - 0.5);    % uniform noise of unit standard deviation
spike_at = floor(rand(1, n_spikes)*n) + 1;     % 1-based spike samples
cond_names = [{'clean'}, arrayfun(@(s) sprintf('noise %g dB', s), snrs, 'UniformOutput', false), ...
    {'baseline wander', 'flat lead', 'spikes', 'clipping'}];
degraded = zeros(numel(cond_names), n); % conditions x samples
degraded(1, :) = clean;
for k = 1 : numel(snrs)
    degraded(1 + k, :) = clean + sqrt(p_clean/10^(snrs(k)/10))*unit_noise;
end
degraded(8, :) = clean + r_max*sin(2*pi*wander_hz*t);
flat = clean;
flat((t >= flat_from) & (t < flat_to)) = 0.0;
degraded(9, :) = flat;
spiky = clean;
spiky(spike_at) = spiky(spike_at) + spike_gain*r_max;
degraded(10, :) = spiky;
degraded(11, :) = min(max(clean, -clip_at*r_max), clip_at*r_max);
index_deg = all_indexes(degraded, w_power, level, f_maternal, fs);
table = zeros(7, numel(cond_names)); % indexes x conditions
for k = 1 : 7
    table(k, :) = index_deg{k};
end
short = [{'clean'}, arrayfun(@(s) sprintf('%g dB', s), snrs, 'UniformOutput', false), ...
    {'wander', 'flat', 'spikes', 'clip'}]; % column titles
fprintf('%-28s%s\n', 'condition', sprintf('%9s', short{:}));
for k = 1 : 7
    fprintf('%-28s%s\n', names{k}, sprintf('%9.3f', table(k, :)));
end

%%
% The clean channel and five of the degraded copies, over 2 to 8 s (the flat stretch included), each drawn
% over the clean channel (grey):
panel = {'clean', 'noise 10 dB', 'noise 0 dB', 'baseline wander', 'flat lead', 'spikes', 'clipping'};
seg = (t >= 2.0) & (t < 8.0);
figure('Position', [50 50 1400 1100]);
tl = tiledlayout(4, 2, 'TileSpacing', 'compact');
for k = 1 : numel(panel)
    nexttile
    plot(t(seg), clean(seg), 'Color', c_thor, 'LineWidth', 0.8);
    hold on
    plot(t(seg), degraded(strcmp(cond_names, panel{k}), seg), 'Color', c_abd, 'LineWidth', 0.9);
    title(panel{k}, 'FontSize', 11, 'FontWeight', 'normal');
    xlim([2 8]);
    if mod(k, 2) == 1, ylabel('record units'); end
    if k >= 6, xlabel('time (s)'); else, set(gca, 'XTickLabel', []); end
end
title(tl, 'The clean channel 8 (grey) and its degraded copies (blue)');
% Figure: what the indexes are given. What to look for: at 10 dB the beats are still clear, at 0 dB they are
% half buried; the wander moves the whole trace, the flat stretch removes four beats, the spikes are much
% taller than the R waves, and the clipping cuts the R waves.

%%
% The next figure follows each index as the noise grows, from the clean channel (left) to -5 dB (right):
x_snr = [40.0 snrs]; % where the clean channel is drawn on the SNR axis (dB)
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 4, 'TileSpacing', 'compact');
for k = 1 : 7
    nexttile
    plot(x_snr, table(k, 1 : numel(x_snr)), 'o-', 'Color', c_abd, 'MarkerFaceColor', c_abd, 'LineWidth', 1.5);
    [xs, order] = sort(x_snr);
    tick_labels = [{'clean'}, arrayfun(@(s) sprintf('%g', s), snrs, 'UniformOutput', false)];
    set(gca, 'XTick', xs, 'XTickLabel', tick_labels(order), 'XDir', 'reverse', 'FontSize', 8);
    xlim([-8 43]); % decreasing SNR from left to right
    title(strrep(names{k}, 'sqi_', ''), 'FontSize', 10, 'FontWeight', 'normal', 'Interpreter', 'none');
    xlabel('noise SNR (dB)');
end
title(tl, 'Each index against the noise level (left: clean; right: noise power three times the ECG''s)');
% Figure: the index of the noisy copies against their SNR. What to look for: the negentropy, the power
% fluctuation and the two periodicity indexes fall steadily as the noise grows and the zero crossings rise
% (noise crosses zero far more often than an ECG), so these five grade the noise level; the power-level
% crossings stay at their clean value down to 10 dB, then jump about (the envelope crosses its level many
% times, then never), so they detect strong noise but do not grade it; the saturation detector hardly moves,
% since noise is not saturation.

%%
% The table below gathers every index (row) for every condition (column): the colour is the change from the
% clean channel, scaled per index by its largest change over the conditions (red: the index rises; blue: it
% falls), the raw value is written in each cell.
summary = {'clean', 'noise 20 dB', 'noise 10 dB', 'noise 0 dB', 'baseline wander', 'flat lead', 'spikes', ...
    'clipping'};
cols = cellfun(@(c) find(strcmp(cond_names, c)), summary);
tab = table(:, cols);
change = tab - tab(:, 1);
scale = max(abs(change), [], 2);
change(scale > 0, :) = change(scale > 0, :)./scale(scale > 0);
change(scale == 0, :) = 0;
pos = linspace(0, 1, 256)';
cmap = interp1([0; 0.5; 1], [c_abd; 1 1 1; c_red], pos); % blue - white - red
figure('Position', [50 50 1400 600]);
imagesc(change, [-1 1]);
colormap(gca, cmap);
for i = 1 : size(tab, 1)
    for j = 1 : size(tab, 2)
        if abs(change(i, j)) > 0.6, tc = 'w'; else, tc = 'k'; end
        text(j, i, sprintf('%.3f', tab(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 10, 'Color', tc);
    end
end
set(gca, 'XTick', 1 : numel(summary), 'XTickLabel', summary, 'FontSize', 9, 'YTick', 1 : 7, ...
    'YTickLabel', names, 'TickLabelInterpreter', 'none');
title('Index x condition: change from the clean channel (red: rises, blue: falls), raw values in the cells', ...
    'FontWeight', 'normal');
% Figure: how each index reacts to each artefact. What to look for: no index sees everything, and some
% react the wrong way. The spikes raise the negentropy and lower the zero crossings, as a cleaner ECG would;
% the wander lowers the zero crossings to almost none, again as if the channel were cleaner, while the
% negentropy collapses. The periodicity indexes fall with noise, wander and spikes, but not for a flat
% stretch; the saturation detector flags the clipping clearly (3.16 % of the samples, against at most 0.2 %
% otherwise), and the beat shape variability and the negentropy fall with it. The two periodicity indexes take
% the same values here except for the flat lead and the clipping, which change the beat shapes but not their
% timing. To choose an index, read the row of the artefact you expect.

%% Fetal QRS matched filters
% sqi_multi_matched_filter correlates every channel with three QRS-like templates (of fetal QRS width) and
% detects the peaks of their envelope at the rough fetal heart rate, 2.2 Hz (132 bpm). Score 1 is a
% spike-to-background ratio and score 2 the beat-to-beat regularity of the envelope. It is applied to the
% abdominal channels 1-5 only (the thoracic channels have no fetal ECG, and their strong maternal QRS
% complexes would win); it returns the peak train of the best channel. The figure zooms on the first 5 s of
% that channel: the peaks of the envelope, searched at the fetal rate, fall on the small fetal QRS complexes
% and on the much larger maternal ones. The scores rate how QRS-like and regular a channel is; a fetal R-peak
% detection needs the maternal ECG to be removed first (see example_periodic_components).
f_fetal = 2.2;     % rough fetal heart rate (Hz)
abdominal = 1 : 5; % channels 1-5
[score1, score2, peaks1, peaks2, rank1, rank2] = sqi_multi_matched_filter(x(abdominal, :), f_fetal, fs);
fprintf('score 1: %s\n', strtrim(sprintf('%.2f ', score1)));
fprintf('fetal matched-filter ranking (score 1): %s\n', strtrim(sprintf('%d ', rank1)));
fprintf('fetal matched-filter ranking (score 2): %s\n', strtrim(sprintf('%d ', rank2)));
best = rank1(1);
idx = find(peaks1);
fprintf('best fetal channel: %d, %d matched-filter peaks, first at samples %s (1-based)\n', best, numel(idx), ...
    strtrim(sprintf('%d ', idx(1:3))));
in_view = idx(t(idx) < 5.0);
figure('Position', [50 50 1400 450]);
plot(t(shown), x(best, shown), 'Color', c_abd, 'LineWidth', 0.9);
hold on
plot(t(in_view), x(best, in_view), 'o', 'Color', c_red, 'MarkerFaceColor', c_red);
title(sprintf('Best channel by score 1: channel %d; the peaks fall on fetal and maternal QRS complexes', best), ...
    'FontWeight', 'normal');
xlim([0 5.0]);
xlabel('time (s)');
ylabel('amplitude (record units)');
legend(sprintf('abdominal channel %d', best), 'matched-filter peaks (searched at 2.2 Hz)', ...
    'Location', 'northeastoutside');
% Figure: the best abdominal channel by the matched filters, with the peaks they found. What to look for:
% the peaks fall at a fetal-like rate, on the small fetal QRS complexes and on the large maternal ones.

function [index, rank] = all_indexes(y, w_power, level, f_maternal, fs)
% The seven indexes of the channels (rows) of y, in the order of names: cell arrays of the indexes and the
% rankings.
index = cell(1, 7);
rank = cell(1, 7);
[index{1}, rank{1}] = sqi_negentropy(y);
[index{2}, rank{2}] = sqi_zero_crossing(y);
[index{3}, rank{3}] = sqi_power_fluctuation(y, w_power);
[index{4}, rank{4}] = sqi_power_level_crossing(y, w_power, level);
[index{5}, rank{5}] = sqi_pseudo_periodicity(y, f_maternal, fs, 'STACKED_BEATS');
[index{6}, rank{6}] = sqi_beat_shape_variability(y, f_maternal, fs, 'STACKED_BEAT_EIG');
[index{7}, rank{7}] = sqi_saturation_detector(y);
end
