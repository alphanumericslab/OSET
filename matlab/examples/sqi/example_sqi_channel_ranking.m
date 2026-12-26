% example_sqi_channel_ranking - Ranking of the independent components of a
%   fetal ECG recording by six signal quality indexes (pseudo-periodicity,
%   R-peak amplitude, non-Gaussianity, spectral energy, power variability and
%   periodicity) and by their vote, segment by segment.
%
% Revision History:
%   2019: First release (testSQIs)
%   2026: Renamed (snake_case); the visual ranking typed in by the user
%       (input) was removed, so the example runs without interaction;
%       jade_r, peak_det_local_search and plot_multichannel_data replace
%       jadeR, PeakDetection and PlotECG. The rankings are 1-based channel
%       numbers. Python twin: python/examples/sqi/example_sqi_channel_ranking.py
%   2026: Renamed from test_sqi_channel_ranking (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% Fetal ECG extraction from abdominal recordings usually starts with a blind source separation
% (here ICA with JADE), followed by the selection of the components that contain the fetal ECG. This
% selection can be automated with signal quality indexes that rank the components by how ECG-like
% they are:
%
% * pseudo-periodicity and periodicity (`sqi_rank_pseudo_periodicity`, `sqi_rank_periodicity`): how
%   regularly the beats repeat, using the R-peaks detected in each component;
% * R-peak amplitude (`sqi_rank_rpeak_amplitude`);
% * non-Gaussianity (`sqi_rank_non_gaussianity`);
% * spectral energy in the ECG band (`sqi_rank_spectral_energy`);
% * power variability (`sqi_rank_power_variability`).
%
% The rankings of the six indexes are then combined by a vote (`sqi_rank_voting`). The procedure is
% repeated in 10-s segments, because the components and their order change from segment to segment.
%
% What to look for: the indexes do not always agree; the vote gives a consensus ranking. The
% component numbers are those of the ICA of each segment (the order of the components may change
% from segment to segment); the vote should rank the fetal ECG component first, as in the last
% segment. The checks below show that the ranking is meaningful: the components of the last segment
% in the order of the vote, the top- and bottom-ranked ones on the same scale, the beat SNR (an
% independent quality measure) against the vote rank, the ranks across the 10 segments, and the rank
% drop of the best component when noise is added to it. Try a different
% average R-peak rate (`average_peak_det_rate`), which is used by the peak detector of the
% periodicity indexes.

clear
close all
clc

%% Data
% Four fetal ECG channels extracted from record ecgca771 of the PhysioNet Non-Invasive Fetal ECG
% Database (SNR 10 dB), 100 s at 1 kHz, processed in 10-s segments.
rec = load('fetal_ecg_0024.mat');
fECGdata = rec.data;
fs = rec.fs;
CH = size(fECGdata, 1);
segLen = 10*fs; % segment length
noSegLen = floor(size(fECGdata, 2)/segLen); % number of segments
average_peak_det_rate = 2.5; % average fetal R-peak rate (Hz)
winLen = 120; % window length of the power variability index

%% ICA and ranking of the components, segment by segment
% In each segment, JADE separates the channels; the components are centered and divided by their
% variance (as in the legacy example), their R-peaks are detected with `peak_det_local_search` (at
% an average rate of 2.5 Hz, the fetal heart rate), and the six indexes rank them. The rankings are
% component numbers (1-based), best first.
rankings = zeros(6, CH, noSegLen); % the six rankings of each segment
voted = zeros(noSegLen, CH); % the voted ranking of each segment
comps = cell(1, noSegLen); % the components of every segment, kept for the checks below
for seg = 1 : noSegLen
    segIND = (seg-1)*segLen+1 : seg*segLen;
    JADEcomp = jade_r(fECGdata(:, segIND), CH)*fECGdata(:, segIND);
    JADEcomp = JADEcomp - mean(JADEcomp, 2);
    JADEcomp = JADEcomp./var(JADEcomp, 0, 2);
    comps{seg} = JADEcomp;
    peaks = cell(1, CH);
    for ch = 1 : CH
        peaks{ch} = peak_det_local_search(JADEcomp(ch,:), average_peak_det_rate/fs, 0);
    end
    [~, indSQI1] = sqi_rank_pseudo_periodicity(JADEcomp, peaks);
    [~, indSQI2] = sqi_rank_rpeak_amplitude(JADEcomp, peaks);
    [~, indSQI3] = sqi_rank_non_gaussianity(JADEcomp);
    [~, indSQI4] = sqi_rank_spectral_energy(JADEcomp, fs);
    [~, indSQI5] = sqi_rank_power_variability(JADEcomp, winLen);
    [~, indSQI6] = sqi_rank_periodicity(JADEcomp, peaks);
    rankings(:, :, seg) = [indSQI1(:)'; indSQI2(:)'; indSQI3(:)'; indSQI4(:)'; indSQI5(:)'; indSQI6(:)'];
    voted(seg, :) = sqi_rank_voting(rankings(:, :, seg));
    fprintf('Segment %d: SQI rankings\n', seg);
    disp(rankings(:, :, seg));
    fprintf('Voted ranking: %s\n', num2str(voted(seg, :)));
end

%% Results
% The printed rankings (the six indexes and the vote) are the same in MATLAB and Python.
% the rankings compared across languages by the example parity check, without the spectral energy index (it
% was left out when it depended on a filter design that differed between the languages; since v5.1.0 it is
% computed from the DFT and agrees too, and it enters the parity check through the vote)
rankings_no_spectral = rankings([1 2 3 5 6], :, :);
t = (0 : segLen - 1) / fs;
vote_rank = zeros(noSegLen, CH); % vote rank (1: best) of every component of every segment
for seg = 1 : noSegLen
    vote_rank(seg, voted(seg, :)) = 1 : CH;
end

%% An independent quality measure: the beat SNR
% The beat SNR (`sqi_beat_snr`, dB) of every component, from its R-peaks detected with
% `peak_det_likelihood` (a different detector from the `peak_det_local_search` of the ranking) and
% beats from 100 ms before to 200 ms after the R-peak (the fetal RR interval is about 400 ms). It
% is not one of the ranking indexes.
beat_snr = zeros(noSegLen, CH);
for seg = 1 : noSegLen
    for c = 1 : CH
        pk = find(peak_det_likelihood(comps{seg}(c, :), fs));
        beat_snr(seg, c) = sqi_beat_snr(comps{seg}(c, :), pk, fs, 'pre_ms', 100, 'post_ms', 200);
    end
end
vr = vote_rank'; bs = beat_snr'; % segment-major order, as in Python
rho = corrcoef(avg_ranks(vr(:)'), avg_ranks(-bs(:)'));
rho = rho(1, 2); % Spearman correlation
fprintf('Spearman correlation between the vote rank and the beat SNR rank (1: highest SNR), all segments: %.2f\n', rho);
fprintf('beat SNR of the vote-first component per segment (dB): %s\n', strjoin(arrayfun(@(s_) ...
    sprintf('%.1f', beat_snr(s_, voted(s_, 1))), 1 : noSegLen, 'UniformOutput', false), ' '));

% **Figure 1.** The components of the last segment in the order of the vote (best at the top), over
% 3 s, with their vote rank and beat SNR; the quality falls down the page.
seg = noSegLen;
win = t >= 2 & t < 5;
figure('Position', [50 50 1400 240 * CH]);
ax = gobjects(1, CH);
for row = 1 : CH
    c = voted(seg, row);
    ax(row) = subplot(CH, 1, row);
    if row == 1, col = [0.84 0.15 0.16]; else, col = [0 0.45 0.74]; end
    plot(t(win), comps{seg}(c, win), 'Color', col);
    ylabel({sprintf('component %d', c), '(a.u.)'});
    title(sprintf('vote rank %d: component %d, beat SNR %.1f dB', row, c, beat_snr(seg, c)), 'FontSize', 10, ...
        'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.01 0]);
    grid on
end
xlabel('Time (s)');
linkaxes(ax, 'x');
sgtitle(sprintf('Independent components of segment %d, best ranked at the top', seg));

% **Figure 2.** The top- and the bottom-ranked components of the last segment over the same three
% fetal beats, on the same y-scale.
top = voted(seg, 1); bot = voted(seg, end);
pk_top = find(peak_det_likelihood(comps{seg}(top, :), fs));
z0 = pk_top(find(t(pk_top) >= 2, 1));
zs = z0 - round(0.1 * fs) : min(z0 + round(1.2 * fs) - 1, segLen);
figure('Position', [50 50 1400 550]);
ax = gobjects(1, 2);
cs = [top, bot]; names = {'top ranked', 'bottom ranked'}; cols = {[0.84 0.15 0.16], [0.4 0.4 0.4]};
for m = 1 : 2
    ax(m) = subplot(2, 1, m);
    plot(t(zs), comps{seg}(cs(m), zs), 'Color', cols{m});
    title(sprintf('%s: component %d (beat SNR %.1f dB)', names{m}, cs(m), beat_snr(seg, cs(m))), 'FontSize', 10, ...
        'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.01 0]);
    ylabel('Amplitude (a.u.)');
    grid on
end
xlabel('Time (s)');
linkaxes(ax, 'xy');

% **Figure 3.** The beat SNR of every component against its vote rank, all segments (left), and the
% vote rank of every component in every segment, annotated with its beat SNR (right). The ICA
% components are re-estimated in every segment, so their numbers and order change from segment to
% segment; what stays stable is that the vote-first component has the highest beat SNR.
figure('Position', [50 50 1400 550]);
subplot(1, 2, 1);
jit = ((0 : noSegLen - 1)' - noSegLen / 2) * 0.015;
plot(vote_rank + jit, beat_snr, 'o', 'Color', [0 0.45 0.74]);
xticks(1 : CH);
xlabel('Vote rank (1: best)');
ylabel('Beat SNR (dB)');
title(sprintf('Beat SNR against vote rank (Spearman %.2f)', rho));
grid on
subplot(1, 2, 2);
imagesc(vote_rank', [1 CH]); colormap(gca, flipud(parula));
for s_ = 1 : noSegLen
    for c = 1 : CH
        if vote_rank(s_, c) <= 2, col = 'k'; else, col = 'w'; end
        text(s_, c, sprintf('%.0f', beat_snr(s_, c)), 'HorizontalAlignment', 'center', 'Color', col, 'FontSize', 8);
    end
end
xticks(1 : noSegLen); yticks(1 : CH);
xlabel('Segment'); ylabel('ICA component');
title('Vote rank per segment (numbers: beat SNR, dB)');
cb = colorbar; cb.Label.String = 'Vote rank';

%% Noise injected into the best component
% Real muscle artifact (NSTDB, `biosignal_noise_gen` mode 2) at 0 dB SNR is added to the top-ranked
% component of the last segment, and the six indexes and the vote are computed again.
comp_n = comps{seg};
comp_n(top, :) = comp_n(top, :) + reshape(biosignal_noise_gen(2, var(comp_n(top, :)), 0, segLen, fs, 1), 1, []);
peaks_n = cell(1, CH);
for ch = 1 : CH
    peaks_n{ch} = peak_det_local_search(comp_n(ch, :), average_peak_det_rate / fs, 0);
end
[~, i1] = sqi_rank_pseudo_periodicity(comp_n, peaks_n);
[~, i2] = sqi_rank_rpeak_amplitude(comp_n, peaks_n);
[~, i3] = sqi_rank_non_gaussianity(comp_n);
[~, i4] = sqi_rank_spectral_energy(comp_n, fs);
[~, i5] = sqi_rank_power_variability(comp_n, winLen);
[~, i6] = sqi_rank_periodicity(comp_n, peaks_n);
rank_n = [i1(:)'; i2(:)'; i3(:)'; i4(:)'; i5(:)'; i6(:)'];
voted_n = sqi_rank_voting(rank_n);
new_rank = find(voted_n == top, 1);
fprintf('component %d: vote rank 1 before, %d after the noise; voted ranking [%s]\n', top, new_rank, strjoin(compose('%d', voted_n(:)'), ' '));

% **Figure 4.** The top-ranked component before and after the noise (same scale), with its vote rank.
figure('Position', [50 50 1400 550]);
ax = gobjects(1, 2);
ax(1) = subplot(2, 1, 1);
plot(t(win), comps{seg}(top, win), 'Color', [0.84 0.15 0.16]);
title(sprintf('Component %d, clean: vote rank 1', top), 'FontSize', 10, 'HorizontalAlignment', 'left', ...
    'Units', 'normalized', 'Position', [0 1.01 0]);
ax(2) = subplot(2, 1, 2);
plot(t(win), comp_n(top, win), 'Color', [0.4 0.4 0.4]);
title(sprintf('Component %d with muscle artifact at 0 dB: vote rank %d', top, new_rank), 'FontSize', 10, ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.01 0]);
for m = 1 : 2
    ylabel(ax(m), 'Amplitude (a.u.)');
    grid(ax(m), 'on');
end
xlabel('Time (s)');
linkaxes(ax, 'xy');

function r = avg_ranks(v)
% Average ranks of the values of v (ties share their mean rank).
r = arrayfun(@(u) sum(v < u) + (sum(v == u) + 1) / 2, v);
end
