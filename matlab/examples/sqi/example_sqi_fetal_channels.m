% example_sqi_fetal_channels - Signal quality indexes of fetal ECG channels:
%   which channels of a maternal-fetal recording carry the fetal ECG.
%
%   Fetal band energy, power deviation, heart rate deviation, matched-filter
%   RR regularity, periodic noise detection and envelope periodicity of the
%   eight channels of a maternal-fetal recording after the maternal ECG is
%   cancelled, their consensus ranking, and their agreement with the fetal
%   beat SNR of each channel.
%
% Revision History:
%   2026: First release. Python twin: python/examples/sqi/example_sqi_fetal_channels.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Signal quality indexes of fetal ECG channels
% In a recording of the abdomen of a pregnant woman, every channel mixes the strong maternal ECG, the small fetal
% ECG and noise. After the maternal ECG is cancelled, the channels are rated by how much fetal ECG they carry.
% These indexes rate each channel from a different angle:
%
% - sqi_fetal_band_energy: the percentage of the channel energy in the fetal ECG band (about 9 to 61 Hz);
% - sqi_power_deviation: the standard deviation of the local power envelope of the normalized channel
%   (large when the energy is concentrated in QRS complexes);
% - sqi_hr_deviation: how far the rate of the dominant peaks is from the expected fetal heart rate (Hz);
% - sqi_matched_filter_rr_regularity: the standard deviation of the RR intervals (samples) found by
%   QRS matched filters (small for a regular fetal rhythm);
% - sqi_periodic_noise_detector: the irregularity (s) of the autocorrelation peaks: a very small value
%   flags a channel dominated by a strictly periodic interference (the ECG's RR intervals vary);
% - sqi_envelope_periodicity: the energy of the envelope spectrum at the harmonics of the beat rate.
%
% The rankings of the six indexes are combined by the vote of sqi_rank_voting into a consensus, and compared
% with a reference: the fetal beat signal-to-noise ratio of each channel (sqi_beat_snr, dB), measured at the
% fetal R-peaks.
%
% The data are the DaISy recording (fetal_ecg_0001): 8 channels, 10 s at 250 Hz; channels 1-5 are abdominal
% (named A1 to A5 below: maternal and fetal ECG) and channels 6-8 thoracic (T1 to T3: maternal ECG only).
%
% What to look for: the abdominal channels rank above the thoracic ones by most indexes and by the reference;
% the indexes disagree on the order within the abdominal channels, and the consensus of their rankings agrees
% with the reference (rank correlation +0.79) without having to know beforehand which single index suits the
% record. Try a wrong expected heart rate (e.g. the maternal 1.3 Hz) and see the HR deviation and the rankings
% change.

clear
close all
clc
% Colours (RGB), the same in the Python twin
c_maternal = [1.000 0.498 0.055]; % maternal R-peaks
c_fetal = [0.173 0.627 0.173];    % fetal R-peaks
c_abd = [0.122 0.467 0.706];      % abdominal channels
c_thor = [0.498 0.498 0.498];     % thoracic channels

%% Data, maternal and fetal R-peaks
% The baseline wander (zero-phase lowpass, 1 Hz cut-off, below the heart rates) is removed; the amplitude units
% of the record are not documented, the indexes do not depend on them. The maternal R-peaks are detected by
% peak_det_likelihood on the thoracic channel T3, where the maternal ECG is clean. The maternal ECG is then
% cancelled in all channels by periodic component analysis (pica, at the maternal R-peaks): its three most
% maternal components are removed. The fetal R-peaks are detected on the residual of A1 by
% peak_det_local_search at the rough fetal heart rate of 2.2 Hz (132 bpm).
rec = load('fetal_ecg_0001.mat');
fs = rec.fs;
x = rec.data - lp_filter_zero_phase(rec.data, 1.0/fs);
[n_ch, n] = size(x);
t = (0 : n - 1)/fs;
names = [arrayfun(@(i) sprintf('A%d', i), 1 : 5, 'UniformOutput', false), ...
    arrayfun(@(i) sprintf('T%d', i), 1 : 3, 'UniformOutput', false)];
fprintf('%d channels, %d samples, fs = %g Hz\n', n_ch, n, fs);

[~, ~, m_idx] = peak_det_likelihood(x(8, :), fs); % maternal R-peaks (1-based)
m_idx = m_idx(:)';
m_train = zeros(1, n);
m_train(m_idx) = 1.0;
[y_m, W_m, A_m] = pica(x, m_train);
k_maternal = 3; % maternal components removed
x_res = x - A_m(:, 1 : k_maternal)*y_m(1 : k_maternal, :);
f_fetal = 2.2; % rough fetal heart rate (Hz)
f_src = x_res(1, :);
[~, f_idx] = peak_det_local_search(abs(f_src - median(f_src)), f_fetal/fs, 1);
f_idx = f_idx(:)';
fprintf('maternal beats: %d, %.0f bpm; fetal beats: %d, %.0f bpm\n', numel(m_idx), ...
    60*fs/median(diff(m_idx)), numel(f_idx), 60*fs/median(diff(f_idx)));

%%
% The figure shows the first 4 s of the eight channels (before the maternal cancellation), one row each, with
% the maternal (orange) and fetal (green, dashed) R-peaks on every row.
view = t < 4.0; % 4 s: five maternal and nine fetal beats
figure('Position', [50 50 1400 1800]);
tiledlayout(n_ch, 1, 'TileSpacing', 'compact');
for i = 1 : n_ch
    nexttile
    if i <= 5, color = c_abd; else, color = c_thor; end
    plot(t(view), x(i, view), 'Color', color, 'LineWidth', 0.9);
    hold on
    lo = min(x(i, view)); hi = max(x(i, view));
    for j = m_idx(t(m_idx) < 4.0)
        hm = plot(t(j)*[1 1], [lo hi], '-', 'Color', [c_maternal 0.7], 'LineWidth', 1.2);
    end
    for j = f_idx(t(f_idx) < 4.0)
        hf = plot(t(j)*[1 1], [lo hi], '--', 'Color', c_fetal, 'LineWidth', 1.4);
    end
    ylabel(names{i}, 'Rotation', 0, 'HorizontalAlignment', 'right');
    set(gca, 'YTick', []);
    xlim([0 4.0]);
    if i == 1
        title('The eight channels with the maternal and fetal R-peaks (A = abdominal, T = thoracic)', ...
            'FontWeight', 'normal');
        legend([hm hf], 'maternal R-peaks', 'fetal R-peaks', 'Location', 'northeastoutside');
    end
    if i < n_ch, set(gca, 'XTickLabel', []); end
end
xlabel('time (s)');
% Figure: the recorded channels, each scaled to its own range. What to look for: the maternal QRS complexes
% dominate every channel; the small fetal QRS complexes, at the green lines, are visible on A1 to A3 between
% the maternal beats, hardly on A4 and A5, and not on the thoracic channels.

%% Indexes of the channels after the maternal cancellation
% The six indexes are computed on the eight residual channels, with settings set for the fetal ECG: the
% expected fetal heart rate is 2.2 Hz; the power envelope window is 0.1 s (shorter than a fetal beat); the
% peaks of sqi_hr_deviation must exceed 30 % of the channel maximum; the periodic interference searched by
% sqi_periodic_noise_detector is near 4 Hz (a typical rate of the square-wave artifacts of some
% amplifiers); sqi_envelope_periodicity uses a 30 ms envelope window (about a fetal QRS width) and +/- 2 DFT
% bins around each harmonic. Each index is oriented so that a larger "goodness" means more fetal-like: the
% band energy, the power deviation, the periodic noise index (a small value flags an interference) and the
% envelope periodicity are better when larger, the HR deviation and the RR irregularity when smaller. The
% rankings of the six indexes are combined by sqi_rank_voting (mean position over the rankings).
%
% The reference is the fetal beat SNR of each residual channel: the power of its average fetal beat over that
% of the beat-to-beat residuals, at the fetal R-peaks, with windows of 100 ms before and 200 ms after each
% R-peak (300 ms, shorter than the fetal RR interval of about 450 ms).
w_power = round(0.1*fs); % power envelope window (samples): 0.1 s
th_peak = 0.3;           % peak threshold of sqi_hr_deviation, fraction of the channel maximum
f_periodic = 4.0;        % rate of the periodic interference searched (Hz)
w_env = round(0.03*fs);  % envelope window of sqi_envelope_periodicity (samples): 30 ms
guard = 2;               % half-width of the harmonic bands (DFT bins)

labels = {'fetal band energy (%)', 'power deviation', 'HR deviation (Hz)', 'RR irregularity (samples)', ...
    'periodic noise index (s)', 'envelope periodicity'};
larger_better = [true; true; false; false; true; true];
values = zeros(6, n_ch); % indexes x channels
values(1, :) = sqi_fetal_band_energy(x_res, fs);
values(2, :) = sqi_power_deviation(x_res, w_power);
values(3, :) = sqi_hr_deviation(x_res, f_fetal, fs, th_peak);
values(4, :) = sqi_matched_filter_rr_regularity(x_res, f_fetal, fs);
values(5, :) = sqi_periodic_noise_detector(x_res, fs, f_periodic);
values(6, :) = sqi_envelope_periodicity(x_res, f_fetal, fs, w_env, guard);
goodness = values;
goodness(~larger_better, :) = -values(~larger_better, :);
rankings = zeros(6, n_ch);
for k = 1 : 6
    [~, rankings(k, :)] = sort(goodness(k, :), 'descend'); % best first; ties keep the channel order
end
[consensus, vote] = sqi_rank_voting(rankings);
consensus = consensus(:)'; vote = vote(:)';
snr_db = sqi_beat_snr(x_res, f_idx, fs, 'pre_ms', 100, 'post_ms', 200);
snr_db = snr_db(:)';
fmt = {'%.1f', '%.3f', '%.3f', '%.1f', '%.3f', '%.2f'};
fprintf('%-26s%s\n', 'channel', sprintf('%7s', names{:}));
for k = 1 : 6
    cells = arrayfun(@(a) sprintf(fmt{k}, a), values(k, :), 'UniformOutput', false);
    fprintf('%-26s%s\n', labels{k}, sprintf('%7s', cells{:}));
end
fprintf('%-26s%s\n', 'fetal beat SNR (dB)', sprintf('%7.1f', snr_db));
fprintf('consensus ranking: %s ; mean positions: %s\n', strjoin(names(consensus), ' '), ...
    strtrim(sprintf('%.2f ', vote)));
[~, ref_rank] = sort(snr_db, 'descend');
fprintf('reference ranking (beat SNR): %s\n', strjoin(names(ref_rank), ' '));

%%
% The heatmap shows each index (column) per channel (row), the channels in the consensus order (best on top):
% each column is scaled to 0 (least fetal-like channel) to 1 (most fetal-like) after the orientation, and the
% raw value is written in each cell. The last column is the reference fetal beat SNR (dB), scaled the same way.
heat = zeros(7, n_ch);
for k = 1 : 6
    heat(k, :) = unit_scale(goodness(k, :));
end
heat(7, :) = unit_scale(snr_db);
heat = heat(:, consensus)'; % channels x columns
raw = [values; snr_db];
raw = raw(:, consensus)';
cmap = [linspace(1, c_abd(1), 256)', linspace(1, c_abd(2), 256)', linspace(1, c_abd(3), 256)'];
fmt_all = [fmt, {'%.1f'}];
figure('Position', [50 50 1400 700]);
imagesc(heat, [0 1]);
colormap(gca, cmap);
hold on
for i = 1 : n_ch
    for j = 1 : 7
        if heat(i, j) > 0.6, tc = 'w'; else, tc = 'k'; end
        text(j, i, sprintf(fmt_all{j}, raw(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 10, 'Color', tc);
    end
end
plot([6.5 6.5], [0.5 n_ch + 0.5], 'k-', 'LineWidth', 2); % separates the reference
col_labels = [strrep(labels, ' (', ' ('), {'reference: beat SNR (dB)'}];
row_labels = arrayfun(@(k) sprintf('%s (vote %.2f)', names{consensus(k)}, vote(k)), 1 : n_ch, ...
    'UniformOutput', false);
set(gca, 'XTick', 1 : 7, 'XTickLabel', col_labels, 'XTickLabelRotation', 15, 'FontSize', 9, ...
    'YTick', 1 : n_ch, 'YTickLabel', row_labels, 'TickLabelInterpreter', 'none');
title('Six indexes per channel, channels in consensus order (best on top); colour: 1 = most fetal-like', ...
    'FontWeight', 'normal');
% Figure: the indexes per channel, each column scaled to 0-1 (darker = more fetal-like), the raw values
% written in the cells; the vote is the mean position of the channel over the six rankings (1 = best). What
% to look for: the thoracic channels sink to the bottom on most columns, as on the reference; within the
% abdominal channels the columns disagree, because each index measures a different property: the band energy
% and the power deviation see where the energy lies, the HR deviation and the RR irregularity only whether the
% dominant peaks have a fetal rhythm, and the periodic noise index looks for an interference that is not in
% this record, so it barely separates the channels. A4 is the clearest disagreement: its fetal beat SNR is as
% good as A5's, but its dominant peaks do not have a regular fetal rhythm (large HR deviation and RR
% irregularity), so the vote puts it near the bottom.

%% The best and the worst channel
% About three fetal beats of the best and the worst residual channel by the consensus, on the same amplitude
% scale, with the fetal R-peaks (green circles).
best = consensus(1); worst = consensus(end);
t0 = t(f_idx(3)) - 0.15;            % from 0.15 s before the third fetal beat ...
zoom = (t >= t0) & (t < t0 + 1.2);  % ... for 1.2 s: about three fetal beats
lim = 1.1*max(max(abs(x_res([best worst], zoom))));
figure('Position', [50 50 1400 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
chosen = [best worst];
for k = 1 : 2
    c = chosen(k);
    nexttile
    if c <= 5, color = c_abd; else, color = c_thor; end
    plot(t(zoom), x_res(c, zoom), 'Color', color, 'LineWidth', 1.2);
    hold on
    in_zoom = f_idx(zoom(f_idx));
    h = plot(t(in_zoom), x_res(c, in_zoom), 'o', 'Color', c_fetal, 'MarkerSize', 8, 'LineWidth', 1.5);
    ylim([-lim lim]);
    xlabel('time (s)');
    if k == 1
        word = 'Best';
        ylabel('after maternal cancellation (record units)');
    else
        word = 'Worst';
        set(gca, 'YTickLabel', []);
        legend(h, 'fetal R-peaks', 'Location', 'northeastoutside');
    end
    title(sprintf('%s: %s, fetal beat SNR %.1f dB', word, names{c}, snr_db(c)), 'FontWeight', 'normal');
end
% Figure: about three fetal beats of the best and the worst channel by the consensus, on the same scale. What
% to look for: on the best channel each fetal R-peak is a clear QRS complex standing out of the residual
% noise; on the worst, nothing stands out at the fetal R-peaks.

%% The indexes against the reference
% Each panel draws one index against the fetal beat SNR, one dot per channel, with the Spearman rank
% correlation (rho) of its goodness with the SNR: rho = 1 when the index ranks the channels exactly as the
% reference does, -1 when it ranks them in the reverse order. The rank correlation is computed here (Pearson
% correlation of the ranks, ties given their mean rank), the same way in both languages.
rho = zeros(1, 6);
for k = 1 : 6
    rho(k) = spearman(goodness(k, :), snr_db);
end
vote_per_channel = zeros(1, n_ch);
vote_per_channel(consensus) = vote;
rho_vote = spearman(-vote_per_channel, snr_db); % a smaller mean position is better
parts = cell(1, 6);
for k = 1 : 6
    parts{k} = sprintf('%s %+.2f', strtok(labels{k}, '('), rho(k));
    parts{k} = strrep(parts{k}, '  ', ' ');
end
fprintf('Spearman rho with the fetal beat SNR: %s; consensus %+.2f\n', strjoin(parts, '; '), rho_vote);
figure('Position', [50 50 1400 800]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
for k = 1 : 6
    nexttile
    hold on
    for c = 1 : n_ch
        if c <= 5, color = c_abd; else, color = c_thor; end
        plot(snr_db(c), values(k, c), 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 7);
        % labels alternately above and below, so that close dots stay readable
        if mod(c - 1, 2) == 0, va = 'bottom'; else, va = 'top'; end
        text(snr_db(c), values(k, c), ['  ' names{c}], 'FontSize', 9, 'VerticalAlignment', va);
    end
    box on
    title(sprintf('%s: rho = %+.2f', labels{k}, rho(k)), 'FontSize', 10, 'FontWeight', 'normal');
    if k > 3, xlabel('fetal beat SNR (dB)'); end
end
title(tl, sprintf('Each index against the reference (blue: abdominal, grey: thoracic); consensus rho = %+.2f', ...
    rho_vote));
% Figure: one dot per channel, the index against the fetal beat SNR; rho is the rank correlation of the
% index's goodness with the SNR. What to look for: the indexes that separate the thoracic channels (left) from
% the abdominal ones (right) have a large rho; the periodic noise index, which looks for something else, has
% the smallest (0: it ranks these channels at random). The consensus (rho +0.79) is not the best single index
% (the envelope periodicity, +0.90) but is close to it, and far safer than trusting an index that happens not
% to suit the record: here the periodic noise index pulls the vote down.

function u = unit_scale(v)
% Scale to [0, 1] over the channels (0.5 when all are equal).
span = max(v) - min(v);
if span == 0
    u = 0.5*ones(size(v));
else
    u = (v - min(v))/span;
end
end

function r = mean_ranks(v)
% Ranks 1..n of v (smallest first), ties given their mean rank.
r = arrayfun(@(a) sum(v < a) + (sum(v == a) + 1)/2, v);
end

function rho = spearman(u, v)
% Spearman rank correlation of u and v.
ru = mean_ranks(u) - (numel(u) + 1)/2;
rv = mean_ranks(v) - (numel(v) + 1)/2;
rho = sum(ru.*rv)/sqrt(sum(ru.^2)*sum(rv.^2));
end
