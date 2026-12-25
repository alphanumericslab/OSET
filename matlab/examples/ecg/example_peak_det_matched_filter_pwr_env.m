% example_peak_det_matched_filter_pwr_env - R-peak detection by a matched
%   filter and its power envelope, with the correction of RR-interval
%   outliers, on an ECG with expert annotations and on an abdominal ECG.
%
% Revision History:
%   2019: First release (testMFPeakDetector)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/ecg/example_peak_det_matched_filter_pwr_env.py
%   2026: Rewritten as a tutorial: the template, the envelope, the R peaks
%       against the expert annotations of ecg_0005 (Se and PPV within
%       150 ms), the baseline removal, the RR correction and the expected
%       rate (the legacy record fetal_ecg_0003). The template is now
%       time-reversed (the impulse response of a matched filter).
%   2026: Renamed from test_peak_det_matched_filter_pwr_env (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% R-peak detection by a matched filter and its power envelope, with RR-interval outlier correction
% A matched filter is the optimal linear detector of a known waveform in white noise: the ECG is
% filtered with the time-reversed template of a beat (equivalently, correlated with the beat), and its
% output peaks where the beats occur. `peak_det_matched_filter_pwr_env` squares the matched filter
% output, smooths it by a moving average of `wlen` samples and takes the square root: a power
% envelope with one bump per beat. The R peaks are the maxima of the envelope found by
% `peak_det_local_search` in windows of about one beat period at the expected rate
% `average_peak_det_rate`. Finally, the RR intervals are smoothed by a running median over
% `PP_diff_wlen` beats, and every RR interval farther than `PP_diff_th` samples from its smoothed
% value (a missed or an extra beat) is replaced by the smoothed value.
%
% Records (datasets/sample-data): a 30 s window of lead 1 of `ecg_0005` (QT database, 250 Hz, in
% mV), with the R peaks of 30 beats marked by an expert, scored within 150 ms (ANSI/AAMI EC57); and
% `fetal_ecg_0003` (abdominal ECG, 1 kHz, units not documented), the record of the legacy example,
% to show the role of the expected rate.
%
% What to look for: the envelope peaks at every beat; the T waves also give envelope bumps, so the
% baseline must be removed first (on the raw ECG four of the 30 beats are lost to their T waves); the
% RR correction repairs the RR intervals of these errors but not the peaks themselves; an expected
% rate below the true heart rate misses beats.

clear
close all
clc

%% Data and template
% A 30 s window of lead 1 of ecg_0005 (597 to 627 s) contains the 30 annotated beats. The baseline
% wander is removed by subtracting a zero-phase low-pass filtered copy (cut-off 0.5 Hz, below the
% heart rate). The template is the QRS complex of the first annotated beat, +/- 60 ms around its R
% peak (about the QRS width), time-reversed: the impulse response of the matched filter.
rec = load('ecg_0005.mat');
fs = rec.fs; % 250 Hz
n0 = round(597.0 * fs); n_len = round(30.0 * fs); % 597 to 627 s
x_raw = rec.data(1, n0 + 1 : n0 + n_len); % mV
x = x_raw - lp_filter_zero_phase(x_raw, 0.5 / fs); % baseline removed
t = (0 : n_len - 1) / fs + 597.0; % s
ref = rec.ann_r(:)' - n0; % expert R peaks, in samples of the window
tol = round(0.150 * fs); % 150 ms (AAMI EC57), in samples
half_tpl = round(0.06 * fs); % +/- 60 ms
beat = x(ref(1) - half_tpl : ref(1) + half_tpl);
template = flip(beat); % matched filter impulse response

% **Figure 1. The template.** Left: 2 s around the first annotated beat, with the template span
% shaded. Right: the template as impulse response of the matched filter (the beat time-reversed).
% What to look for: the template covers the QRS complex only; a longer one would include the P and T
% waves and blur the timing of the envelope peaks.
figure('Position', [50 50 1400 400]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
nexttile([1 2]);
w = abs(t - t(ref(1))) <= 1.0;
plot(t(w), x(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 1); hold on
yl = [min(x(w)) max(x(w))];
patch(t(ref(1) + half_tpl * [-1 1 1 -1]), yl([1 1 2 2]), [1 0.5 0.05], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(t(ref(1)), x(ref(1)), 'o', 'Color', [0.17 0.63 0.17], 'MarkerSize', 10, 'LineWidth', 2);
xlabel('time (s)');
ylabel('amplitude (mV)');
title('ecg\_0005, lead 1: the beat cut as template');
legend({'lead 1, baseline removed', 'template span', 'expert R peak'}, 'Location', 'northeast');
xlim([t(find(w, 1)) t(find(w, 1, 'last'))]);
grid on
nexttile;
tt = (0 : numel(template) - 1) / fs * 1000.0;
plot(tt, template, 'o-', 'Color', [1 0.5 0.05], 'MarkerSize', 4, 'MarkerFaceColor', [1 0.5 0.05]);
xlabel('time (ms)');
ylabel('amplitude (mV)');
title(sprintf('Impulse response (%d samples)', numel(template)));
grid on

%% Detection and RR-interval correction
% The parameters, each with its reason:
%
% * `wlen` = 50 ms: the moving-average window of the power envelope, about half a QRS width, so that
%   each QRS gives one smooth bump;
% * `average_peak_det_rate` = 1.5 Hz: a little above the heart rate of the record (about 1.37 Hz,
%   82 bpm), since the search window spans one beat period at this rate (a lower rate gives a window
%   longer than the RR interval, and beats are missed);
% * `PP_diff_wlen` = 5 beats and `type` = 'median': the RR intervals are compared with their running
%   median over 5 beats;
% * `PP_diff_th` = 200 ms (50 samples): a missed or an extra beat changes an RR interval by hundreds
%   of milliseconds, much more than the normal beat-to-beat variation (tens of milliseconds).
%
% The detector is run on the ECG with the baseline removed, and on the raw ECG for comparison.
wlen = round(0.05 * fs); % samples (50 ms)
average_peak_det_rate = 1.5; % Hz
PP_diff_wlen = 5; % beats
PP_diff_th = round(0.2 * fs); % samples (200 ms)
[rr_corrected, rr_raw, peak_indexes, envelope] = peak_det_matched_filter_pwr_env( ...
    x, template, 'median', wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs);
[rr_corrected_raw, rr_raw_raw, peak_indexes_raw, envelope_raw] = peak_det_matched_filter_pwr_env( ...
    x_raw, template, 'median', wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs);
runs_ecg = {'baseline removed', peak_indexes, rr_corrected, rr_raw; ...
    'raw ECG', peak_indexes_raw, rr_corrected_raw, rr_raw_raw};
for k = 1 : 2
    [name, idx, rr_c, rr_r] = runs_ecg{k, :};
    [matched, false_det, missed, err] = score_beats(idx, ref, tol);
    [se, ppv] = se_ppv(idx, ref, tol);
    fprintf(['%16s: %d peaks in 30 s; annotated beats: %d matched, %d missed, %d false: Se %.1f %%, ' ...
        'PPV %.1f %%, error %+.1f ms; %d RR intervals corrected\n'], name, numel(idx), numel(matched), ...
        numel(missed), numel(false_det), se, ppv, mean(err) / fs * 1000.0, sum(rr_c ~= rr_r));
end
[~, ~, missed_raw] = score_beats(peak_indexes_raw, ref, tol);
fprintf('raw ECG: beat missed at %s s\n', strjoin(compose('%.2f', t(missed_raw)), ', '));

% **Figure 2. The two stages, on 10 s.** Top: the ECG (baseline removed) with the expert R peaks
% (green bars) and the detected peaks (red circles). Bottom: the power envelope of the matched
% filter output, with the detections at its maxima. What to look for: one envelope bump per QRS,
% with every annotated beat detected within a few milliseconds; the detections are the envelope
% maxima, not the ECG maxima, so the circles sit on the QRS slope, close to the R peak. The smaller
% bumps between the beats are the T waves, which also resemble the template a little.
w = t >= 605.0 & t <= 615.0;
rw = ref(w(ref));
dw = peak_indexes(w(peak_indexes));
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t(w), x(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
hv = plot([t(rw); t(rw)], repmat([min(x(w)); max(x(w))], 1, numel(rw)), 'Color', [0.17 0.63 0.17 0.4], 'LineWidth', 3);
hd = plot(t(dw), x(dw), 'ro', 'MarkerSize', 10, 'LineWidth', 2);
ylabel('amplitude (mV)');
title('ecg\_0005, lead 1: R peaks of peak\_det\_matched\_filter\_pwr\_env');
legend([hv(1) hd], {'expert R peaks', 'detected'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on
ax2 = nexttile;
plot(t(w), envelope(w), 'Color', [0.58 0.4 0.74], 'LineWidth', 1.2); hold on
plot(t(dw), envelope(dw), 'ro', 'MarkerSize', 10, 'LineWidth', 2);
ylabel('envelope (a.u.)');
xlabel('time (s)');
ylim([0, 1.3 * max(envelope(w))]); % room for the legend
legend({'power envelope of the matched filter output', 'envelope maxima (R peaks)'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on
linkaxes([ax1 ax2], 'x');
xlim([605 615]);

% **Figure 3. Why the baseline must be removed (601 to 605 s).** Left: on the raw ECG, the baseline
% wander passes through the matched filter (the template has a non-zero mean), so the T waves and the
% slow baseline give envelope bumps as large as the QRS complexes: the detections of the beats at
% 601.4, 602.2 and 602.9 s land on their T waves (orange triangles: the missed beats). Right: with
% the baseline removed, every beat is found.
w = t >= 601.0 & t <= 605.0;
figure('Position', [50 50 1400 650]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
cases = {x_raw, envelope_raw, peak_indexes_raw, 'raw ECG'; x, envelope, peak_indexes, 'baseline removed'};
for col = 1 : 2
    [sig, env, idx, ttl] = cases{col, :};
    [~, false_det, missed] = score_beats(idx, ref, tol);
    d = idx(w(idx));
    m = missed(w(missed));
    nexttile(col);
    plot(t(w), sig(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 1); hold on
    plot(t(d), sig(d), 'ro', 'MarkerSize', 10, 'LineWidth', 2);
    plot([NaN t(m)], [NaN sig(m)], 'v', 'Color', [1 0.5 0.05], 'MarkerFaceColor', [1 0.5 0.05], 'MarkerSize', 10);
    ylabel('amplitude (mV)');
    title(sprintf('%s: %d missed, %d false', ttl, numel(missed), numel(false_det)));
    legend({'lead 1', 'detected', 'annotated beat missed'}, 'Location', 'northeast', 'FontSize', 8);
    xlim([601 605]);
    grid on
    nexttile(2 + col);
    plot(t(w), env(w), 'Color', [0.58 0.4 0.74], 'LineWidth', 1.2); hold on
    plot(t(d), env(d), 'ro', 'MarkerSize', 10, 'LineWidth', 2);
    ylabel('envelope (a.u.)');
    xlabel('time (s)');
    xlim([601 605]);
    grid on
end

% **Figure 4. The RR-interval correction (raw ECG).** The RR intervals of the detections on the raw
% ECG (grey), the corrected ones (red) and those of the expert annotations (green). What to look
% for: each misplaced detection makes one RR interval too long and the next too short; they differ
% from their running median by more than 200 ms and are replaced by it, so the corrected series
% follows the expert one. The correction repairs the RR series (for heart-rate analysis), not the
% peak positions.
figure('Position', [50 50 1400 400]);
plot(t(peak_indexes_raw(2 : end)), rr_raw_raw / fs * 1000.0, 'o-', 'Color', [0.6 0.6 0.6], 'MarkerSize', 6, 'MarkerFaceColor', [0.6 0.6 0.6]); hold on
plot(t(peak_indexes_raw(2 : end)), rr_corrected_raw / fs * 1000.0, 's--', 'Color', [0.84 0.15 0.16], 'MarkerSize', 5, 'MarkerFaceColor', [0.84 0.15 0.16]);
plot(t(ref(2 : end)), diff(ref) / fs * 1000.0, '^-', 'Color', [0.17 0.63 0.17], 'MarkerSize', 6, 'MarkerFaceColor', [0.17 0.63 0.17]);
xlabel('time (s)');
ylabel('RR interval (ms)');
xlim([597 627]);
title('ecg\_0005, lead 1 (raw ECG): RR intervals before and after the outlier correction');
legend({'RR intervals, detected', 'RR intervals, corrected', 'RR intervals, expert annotations'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on

%% The expected rate
% The legacy example detected the beats of `fetal_ecg_0003` (abdominal ECG, 1 kHz) with a template
% cut from the record itself (samples 3420 to 3490, 71 ms), a 50 ms envelope window and an expected
% rate of 1 Hz. The beat of this template recurs about every 0.39 s (about 155 bpm), so the rate is
% set to 2.6 Hz here, a little above it, and both are compared.
rec2 = load('fetal_ecg_0003.mat');
fs2 = rec2.fs; % 1000 Hz
x2 = rec2.data(1, :); % units not documented
x2 = x2 - lp_filter_zero_phase(x2, 0.5 / fs2); % baseline removed
t2 = (0 : numel(x2) - 1) / fs2;
template2 = flip(x2(3420 : 3490)); % time-reversed
wlen2 = round(0.05 * fs2); % samples (50 ms)
rates = [1.0, 2.6]; % Hz
runs = cell(numel(rates), 2);
for k = 1 : numel(rates)
    [~, ~, idx2, env2] = peak_det_matched_filter_pwr_env(x2, template2, 'median', wlen2, 5, round(0.2 * fs2), ...
        rates(k), fs2);
    runs(k, :) = {idx2, env2};
    fprintf('fetal_ecg_0003, expected rate %.1f Hz: %d peaks in 20 s, median RR %.0f ms\n', rates(k), ...
        numel(idx2), median(diff(idx2)) / fs2 * 1000.0);
end

% **Figure 5. An expected rate below the heart rate misses beats (fetal_ecg_0003, 5 s).** Top: the
% ECG with the detections of both runs. Bottom: the envelope. What to look for: with 1 Hz, the search
% window (about 1 s) holds two or three beats and keeps only the largest envelope peak (blue
% crosses); with 2.6 Hz every beat of the template's rhythm is detected (red circles).
w2 = t2 >= 2.0 & t2 <= 7.0;
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t2(w2), x2(w2), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on
ax2 = nexttile;
plot(t2(w2), runs{2, 2}(w2), 'Color', [0.58 0.4 0.74], 'LineWidth', 1.2); hold on
styles = {{'x', 'Color', [0.12 0.47 0.71], 'MarkerSize', 11, 'LineWidth', 2.2}, {'o', 'Color', [0.84 0.15 0.16], 'MarkerSize', 10, 'LineWidth', 2}};
for k = 1 : numel(rates)
    [idx2, env2] = runs{k, :};
    d = idx2(w2(idx2));
    plot(ax1, t2(d), x2(d), styles{k}{:}, 'LineStyle', 'none');
    plot(ax2, t2(d), env2(d), styles{k}{:}, 'LineStyle', 'none');
end
ylabel(ax1, 'amplitude (a.u.)');
title(ax1, 'fetal\_ecg\_0003: the expected rate of peak\_det\_matched\_filter\_pwr\_env');
legend(ax1, {'abdominal ECG, baseline removed', sprintf('detected, 1.0 Hz (%d peaks in 20 s)', numel(runs{1, 1})), ...
    sprintf('detected, 2.6 Hz (%d peaks in 20 s)', numel(runs{2, 1}))}, 'Location', 'northeast', 'Orientation', 'horizontal');
ylabel(ax2, 'envelope (a.u.)');
xlabel(ax2, 'time (s)');
legend(ax2, {'power envelope', 'envelope maxima, 1.0 Hz', 'envelope maxima, 2.6 Hz'}, 'Location', 'northeast', 'Orientation', 'horizontal');
for a = [ax1 ax2]
    yl = ylim(a);
    ylim(a, [yl(1), yl(2) + 0.35 * diff(yl)]); % room for the legend
    grid(a, 'on');
end
linkaxes([ax1 ax2], 'x');
xlim(ax2, [2 7]);

%% Things to try
%
% * Use the 'NON-CAUSAL' mode (zero-phase filters) and compare the timing errors.
% * Cut a template with the P and T waves (+/- 300 ms) and look at the envelope.
% * Lower `PP_diff_th` to 50 ms and see which RR intervals are corrected.

function [matched, false_det, missed, err] = score_beats(det, ref, tol)
% Detections det scored against the reference beats ref (sample indexes; tol in samples): each
% reference beat is paired with the closest detection not yet paired, if it is within tol (one to
% one). Only the detections between ref(1) - tol and ref(end) + tol are scored, since the beats
% outside the annotated span have no reference. matched: the paired detections; false_det: the
% detections of the span left unpaired; missed: the reference beats left unpaired; err: matched
% detection minus reference beat (samples), one per matched beat.
det = det(det >= ref(1) - tol & det <= ref(end) + tol);
used = false(size(det));
missed = []; err = [];
for r = ref
    d = abs(det - r);
    d(used) = inf;
    [dmin, j] = min(d);
    if ~isempty(d) && dmin <= tol
        used(j) = true;
        err(end + 1) = det(j) - r; %#ok<AGROW>
    else
        missed(end + 1) = r; %#ok<AGROW>
    end
end
matched = det(used);
false_det = det(~used);
end

function [se, ppv] = se_ppv(det, ref, tol)
% Sensitivity and positive predictive value (%) of det against ref (score_beats)
[matched, false_det, missed] = score_beats(det, ref, tol);
tp = numel(matched);
se = 100.0 * tp / (tp + numel(missed));
ppv = 100.0 * tp / max(tp + numel(false_det), 1);
end
