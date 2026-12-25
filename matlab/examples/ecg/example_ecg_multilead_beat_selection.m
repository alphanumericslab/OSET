% example_ecg_multilead_beat_selection - Multilead average beats: trimmed
%   mean, selection of similar beats and the synchrony of a wave.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_multilead_beat_selection.py
%   2026: A corrupted-beat comparison of the mean, median and trimmed mean; the edge transient of the
%       rejected beat; P-wave segments and a TP-segment negative control of the synchrony index
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Multilead average beats: trimmed mean, selection of similar beats and the synchrony of a wave
% The average beat of a 12-lead ECG summarizes the record, but it is only as good as the beats that
% go into it. This example builds the average beat of a PTB-XL record and checks it:
%
% * `avg_beat_trimmed_multilead`: the trimmed mean of the beats at every sample (the extreme values
%   are cut), a compromise between the mean (efficient) and the median (robust);
% * `beat_select_similar`: the beats whose ST-T segment (all leads together) matches the median
%   segment of the group, by correlation and relative RMS difference;
% * `wave_synchrony_index`: how well a wave of the average beat (here the P and T waves) is
%   time-locked to the beats it was averaged from: a real wave repeats in every beat (high
%   correlation, energy ratio near one), while noise averaged into a wave-like bump does not.
%
% The beats are found with the chain of the 12-lead tools: diagnostic prefilter
% (`ecg_prefilter_diagnostic`), R-peaks (`peak_det_likelihood`, refined on all leads by
% `peak_det_refine_multilead`), beat clusters (`beat_clustering_correlation`; cluster 0 in Python,
% 1 in MATLAB, holds the dominant beats), median beat (`avg_beat_multilead`) and its delineation
% (`ecg_delineate_avg_beat`).
%
% What to look for: the trimmed mean and the median beats are nearly identical on this regular
% record, and both resist a beat corrupted by an artefact that pulls the plain mean away; all beats
% but the last one (shifted by the edge transient of the high-pass filter at the end of the record)
% are similar in their ST-T segment; the T wave, and to a lesser degree the small P wave, are
% synchronous with the beats, while a window of the TP segment (no wave) is not. Try a smaller trim,
% or a stricter min_corr in beat_select_similar.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data, R-peaks and the dominant beats
% Record ecg_0006 (PTB-XL, 12 leads, 10 s at 500 Hz, stored as integers of 1 uV, i.e. 1000 per
% mV). The prefilter (its defaults: 0.5 Hz zero-phase high-pass, automatic mains notch) removes
% the baseline; the R-peaks of `peak_det_likelihood` (its third output, the sample indexes) are
% refined on all leads. The R-peak indexes are 1-based in MATLAB and 0-based in Python.
rec = load('ecg_0006.mat');
fs = double(rec.fs); % Hz
raw = double(rec.data); % uV
x = ecg_prefilter_diagnostic(raw, fs);
[~, ~, cand] = peak_det_likelihood(x, fs);
r = peak_det_refine_multilead(x, fs, cand);
[labels, lags, corr] = beat_clustering_correlation(x, fs, r);
pos = r + lags; % alignment samples of the beats
normal = labels == 1; % the dominant cluster
fprintf('fs = %g Hz, %d leads; %d beats, %d in the dominant cluster; R-peaks %s\n', fs, size(x, 1), ...
    length(r), sum(normal), mat2str(r(:)'));

%% Median and trimmed-mean beats
% The beat window is 500 ms before and 700 ms after the R-peak (the P wave before, the T wave
% after, at a heart rate near 60 bpm); only the dominant beats whose window lies inside the record
% are averaged. The trimmed mean cuts 25 % of the values at each end (trim = 0.25: the
% interquartile mean).
%
% What to look for in the figure (lead V2): the individual beats (gray) and the two averages, which
% coincide: the trimmed mean of a record without outlying beats is nearly its median (a relative RMS
% difference of about 3 %).
pre = round(0.5*fs); post = round(0.7*fs); % samples: 500 ms before and 700 ms after the R-peak
p_normal = pos(normal);
use = p_normal(p_normal - pre >= 1 & p_normal + post <= size(x, 2));
[avg, n_beats] = avg_beat_multilead(x, use, pre, post, 'method', 'median');
trim = 0.25; % fraction cut at each end: the interquartile mean
[avg_t, n_t] = avg_beat_trimmed_multilead(x, use, pre, post, 'trim', trim);
diff_rms = sqrt(mean((avg_t(:) - avg(:)).^2))/sqrt(mean(avg(:).^2));
fprintf('%d beats averaged; trimmed mean vs median beat: relative RMS difference %.4f\n', length(use), diff_rms);
tb = ((0 : pre + post) - pre)/fs*1000; % ms from the R-peak
lead = 8; % V2 (1-based lead 8: I, II, III, aVR, aVL, aVF, V1, V2, ...)
beats_v2 = beat_matrix(x(lead, :), pos, pre, post);
figure('Position', [50 50 1400 450]);
colororder(gcf, line_colors);
h_beats = plot(tb, beats_v2(normal, :)', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.6); hold on;
h_med = plot(tb, avg(lead, :), 'b', 'LineWidth', 1.5);
h_trim = plot(tb, avg_t(lead, :), 'k--', 'LineWidth', 1.5);
grid on; title('Lead V2: the median and trimmed-mean beats coincide');
xlabel('time from the R-peak (ms)'); ylabel('V2 (uV)');
legend([h_med, h_trim, h_beats(1)], 'median beat', 'trimmed mean (25 %)', 'individual beats', 'Location', 'eastoutside');

%% One corrupted beat: mean, median and trimmed mean
% The robust averages earn their keep when a beat is corrupted. Here a copy of the record gets an
% artefact on one beat (beat 5): a Gaussian bump of 1000 uV and 40 ms width (SD) at 150 ms after
% its R-peak, on every lead (as an electrode movement would add), and the three averages are
% compared with the median beat of the clean record. What to look for in the figure (lead V2, the
% ST-T segment): the mean beat carries one ninth of the bump (about 110 uV), the median and the
% trimmed mean (which cuts the two extreme beats of nine at each end) do not move.
bad_beat = 5; % 1-based: beat 5
bump_uv = 1000; bump_ms = 40; bump_at_ms = 150; % uV, ms (SD), ms after the R-peak
n = 1 : size(x, 2);
xc = x + bump_uv * exp(-0.5 * ((n - pos(bad_beat) - bump_at_ms * fs / 1000) / (bump_ms * fs / 1000)).^2);
avg_names = {'mean', 'median', sprintf('trimmed mean (%.0f %%)', 100 * trim)};
avgs = {avg_beat_multilead(xc, use, pre, post, 'method', 'mean'), ...
    avg_beat_multilead(xc, use, pre, post, 'method', 'median'), ...
    avg_beat_trimmed_multilead(xc, use, pre, post, 'trim', trim)};
for i = 1 : 3
    err = sqrt(mean((avgs{i}(:) - avg(:)).^2)) / sqrt(mean(avg(:).^2));
    fprintf('corrupted beat 5, %s: relative RMS difference from the clean median beat %.3f\n', avg_names{i}, err);
end
figure('Position', [50 50 1400 450]);
plot(tb, beat_matrix(xc(lead, :), pos(bad_beat), pre, post), 'r', 'LineWidth', 0.8); hold on; grid on;
plot(tb, avg(lead, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 3);
styles = {'-', '--', ':'}; scol = {line_colors(1, :), 'k', line_colors(3, :)};
for i = 1 : 3, plot(tb, avgs{i}(lead, :), styles{i}, 'Color', scol{i}, 'LineWidth', 1.5); end
xlim([-100 600]); ylim([-300 1300]);
title('One corrupted beat of nine: the mean moves by a ninth of the artefact, the median and the trimmed mean do not');
xlabel('time from the R-peak (ms)'); ylabel('V2 (uV)');
legend([{'the corrupted beat', 'median beat of the clean record'}, avg_names], 'Location', 'eastoutside');

%% Delineation of the median beat and selection of similar beats
% `ecg_delineate_avg_beat` gives the wave boundaries of the median beat (its alignment sample is
% pre, the R-peak; the median RR interval in ms sets its search windows). `beat_select_similar`
% compares the ST-T segment, from the QRS offset to the T-wave offset (relative to the R-peak), of
% every beat with the median segment, with its defaults: a correlation of at least 0.9 and a
% relative RMS difference of at most 0.5.
%
% What to look for in the figure: (left) the beats of V2 with the delineated segments of the median
% beat shaded (P wave, and the ST-T segment compared by beat_select_similar), the rejected beat in red;
% (right) the ST-T correlation of each beat with the median segment, and the 0.9 threshold.
rr_ms = median(diff(r))*1000/fs;
center = pre + 1; % 1-based alignment sample of the median beat
out = ecg_delineate_avg_beat(avg, fs, center, rr_ms);
g = out.global_points;
fprintf('median beat: QRS %.0f ms, QT %.0f ms (median RR %.0f ms)\n', (g.qrs_offset - g.qrs_onset)/fs*1000, ...
    (g.t_offset - g.qrs_onset)/fs*1000, rr_ms);
[keep, c_st, rel_rms] = beat_select_similar(x, pos, g.qrs_offset - center, g.t_offset - center);
fprintf('ST-T similar beats: %d of %d; correlations %s\n', sum(keep), numel(keep), mat2str(round(c_st(:)', 3)));
ms = @(n) (n - center)/fs*1000; % sample of the median beat -> ms from the R-peak
keep = logical(keep(:)');
figure('Position', [50 50 1400 450]);
colororder(gcf, line_colors);
subplot(1, 3, [1 2]);
h_p = patch(ms([g.p_onset g.p_offset g.p_offset g.p_onset]), [-1 -1 1 1]*2000, [0.17 0.63 0.17], ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none'); hold on;
h_st = patch(ms([g.qrs_offset g.t_offset g.t_offset g.qrs_offset]), [-1 -1 1 1]*2000, [1 0.5 0.05], ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none');
h_sel = plot(tb, beats_v2(keep, :)', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
h_rej = plot(tb, beats_v2(~keep, :)', 'r', 'LineWidth', 1.2);
h_med = plot(tb, avg(lead, :), 'k', 'LineWidth', 1.5);
ylim([min(beats_v2(:)) max(beats_v2(:))] + [-1 1]*100); grid on;
title('beat_select_similar on the ST-T segment (lead V2 shown)', 'Interpreter', 'none');
xlabel('time from the R-peak (ms)'); ylabel('V2 (uV)');
legend([h_p, h_st, h_med, h_sel(1), h_rej(1)], 'P wave', 'ST-T segment', 'median beat', 'selected beats', ...
    'rejected beat', 'Location', 'southwest', 'FontSize', 8);
subplot(1, 3, 3);
b = bar(1 : numel(keep), c_st, 'FaceColor', 'flat'); hold on;
b.CData = repmat([0.6 0.6 0.6], numel(keep), 1); b.CData(~keep, :) = repmat([1 0 0], sum(~keep), 1);
h_thr = yline(0.9, 'k--', 'LineWidth', 1);
ylim([0.5 1.0]); grid on;
title('ST-T correlation of each beat'); xlabel('beat'); ylabel('correlation');
legend(h_thr, 'min_corr = 0.9', 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 8);

% The rejected beat is the last one, and its whole window is shifted down (its level 80 to 60 ms
% before the R-peak, in the PR segment, printed below against that of the other beats, filtered and
% raw): by about 85 uV after the filter, of which about 30 uV is in the raw samples. Its T wave is
% complete (the record ends about 20 ms after its T end): most of the shift is the edge transient of
% the zero-phase high-pass prefilter at the end of the record. Taking the beat out of the average is
% the right decision, for a reason that is not in the beat itself.
lvl = @(sig, p) mean(sig(p - round(0.08 * fs) : p - round(0.06 * fs) - 1)); % uV, 80-60 ms before
last = numel(pos);
lv_x = arrayfun(@(p) lvl(x(lead, :), p), pos(1 : last - 1));
lv_raw = arrayfun(@(p) lvl(raw(lead, :), p), pos(1 : last - 1));
fprintf(['V2 level 80-60 ms before the R-peak: last beat %.0f uV filtered, %.0f uV raw; median of the other beats ' ...
    '%.0f uV filtered, %.0f uV raw\n'], lvl(x(lead, :), pos(last)), lvl(raw(lead, :), pos(last)), median(lv_x), ...
    median(lv_raw));

%% Synchrony of the P and T waves with the beats
% For each wave, the segment between its onset and offset on the median beat is compared with the
% same segment of every dominant beat: the median correlation and the energy ratio (average over
% beats) are near one for a wave that repeats in every beat. As a negative control, the same
% indices on a window of the TP segment (500 to 600 ms after the R-peak, after the T wave and
% before the next P wave, about as long as the P wave), where nothing is time-locked to the beats:
% the beats' segments are noise and baseline residue, which the averaging cancels.
%
% What to look for in the figure (lead II, where the P wave is largest): the P-wave segments of the
% beats (gray) follow the P wave of the median beat (the segment means removed, as in the index); in
% the TP window the beats scatter around a flat average.
ctrl_ms = [500 600]; % ms after the R-peak: the TP segment
win_names = {'P wave', 'T wave', 'TP window (control)'};
wins = {[g.p_onset, g.p_offset], [g.t_onset, g.t_offset], center + round(ctrl_ms * fs / 1000)};
sync = zeros(3, 3);
for k = 1 : 3
    [c_w, e_w, n_w] = wave_synchrony_index(x, pos(normal), avg, center, wins{k}(1), wins{k}(2));
    sync(k, :) = [c_w, e_w, n_w];
    fprintf('%s: median correlation %.3f, energy ratio %.3f (%d beats)\n', win_names{k}, c_w, e_w, n_w);
end
lead_ii = 2; % 1-based: lead II
beats_ii = beat_matrix(x(lead_ii, :), pos(normal), pre, post);
figure('Position', [50 50 1400 450]);
show = [1 3];
for s_i = 1 : 2
    k = show(s_i);
    kk = wins{k}(1) : wins{k}(2);
    seg = beats_ii(all(isfinite(beats_ii(:, kk)), 2), kk); % the beats with the segment in the record
    seg = seg - mean(seg, 2);
    subplot(1, 2, s_i); hold on; grid on;
    h_b = plot(tb(kk), seg', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);
    h_m = plot(tb(kk), avg(lead_ii, kk) - mean(avg(lead_ii, kk)), 'k', 'LineWidth', 2);
    ylim([-100 110]);
    title(sprintf('%s: correlation %.2f, energy ratio %.2f', win_names{k}, sync(k, 1), sync(k, 2)));
    xlabel('time from the R-peak (ms)');
    if s_i == 1, ylabel('lead II, segment mean removed (uV)'); end
    legend([h_m, h_b(1)], 'median beat', 'beats', 'Location', 'northwest', 'FontSize', 8);
end
sgtitle('A time-locked wave survives the averaging; the TP-segment noise does not');
% The P wave is time-locked (correlation about 0.85) though smaller than the noise of single beats
% (energy ratio about 0.7), the T wave strongly; the TP control gives a low correlation and an energy
% ratio far below one: what an unlocked atrial activity (fibrillatory waves) would give in the P
% window.

function out = beat_matrix(sig, positions, pre, post)
% The windows [-pre, post] of the given beats (rows), NaN outside the record.
out = nan(numel(positions), pre + post + 1);
for i = 1 : numel(positions)
    p = positions(i);
    lo = max(p - pre, 1); hi = min(p + post, numel(sig));
    out(i, lo - (p - pre) + 1 : hi - (p - pre) + 1) = sig(lo : hi);
end
end
