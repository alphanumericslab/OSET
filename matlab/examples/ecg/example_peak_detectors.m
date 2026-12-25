% example_peak_detectors - More R-peak detectors of OSET, one point each,
%   on real ECGs.
%
%   A compact tour of the single-lead R-peak detectors that have no
%   tutorial of their own, each on a real record with the one property that
%   sets it apart, and pointers to the tutorials of the other detectors.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_peak_detectors.py
%   2026: One figure per detector (a failing setting and its repair);
%       peak_det_amp_threshold added; pointers to the other peak-detector
%       tutorials.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% More R-peak detectors of OSET, one point each, on real ECGs
% A compact tour of the single-lead R-peak detectors of `ecg/peak_detection` that have no tutorial of
% their own, each shown on a real record with the one property that sets it apart:
%
% * `peak_det_simple` and `peak_det_amp_threshold`: the extremum of each window of about one expected
%   beat period, and the same with a rejection of the small extrema;
% * `peak_det_adaptive_hr`: the same search, with a window that follows the heart rate;
% * `peak_det_pan_tompkins`: the published Pan-Tompkins detector, with adaptive thresholds;
% * `peak_det_matched_filter_robust`: a matched filter without a threshold, with passes that adapt
%   the search window to the heart rate;
% * `peak_det_matched_filter_segment`: a matched filter whose template is a segment of the ECG, with
%   the correction of the RR-interval outliers;
% * `peak_det_top_local_maxima` and `peak_det_intermed`: the largest local maxima, and the dominant
%   wave between consecutive R peaks (here the T waves).
%
% The other detectors have their own notebooks: `peak_det_likelihood` and
% `peak_det_likelihood_long_recs` (ecg/example_peak_det_likelihood, the flagship), `peak_det_local_search`,
% `peak_det_modified_pan_tompkins` and `peak_det_matched_filter` (ecg/example_peak_detection),
% `peak_det_matched_filter_pwr_env` (ecg/example_peak_det_matched_filter_pwr_env),
% `peak_det_two_stage_matched_filter` (ecg/example_peak_det_two_stage_matched_filter), and the multilead
% corrections `peak_det_refine_multilead`, `peak_det_reject_low_energy` and `peak_det_gap_search`
% (ecg/example_multilead_peaks_and_pacing).
%
% Records (datasets/sample-data): lead 2 of `ecg_0005` (15 min Holter ECG at 250 Hz, QT database, in
% mV, with 30 R peaks and T waves annotated by an expert between 601 and 623 s), its lead 1 for the T
% waves, and channel 2 of `ecg_0004` (8.7 s at 128 Hz, units not documented), with large T waves. The
% detections are scored against the annotated R peaks within 150 ms (ANSI/AAMI EC57).
%
% What to look for: each figure shows one setting that makes a detector fail, and the option or the
% detector that repairs it.

clear
close all
clc
gray = [0.25 0.25 0.25]; red = [0.84 0.15 0.16]; green = [0.17 0.63 0.17]; blue = [0.12 0.47 0.71];
purple = [0.58 0.4 0.74];

%% Data
% The baseline wander of each ECG is removed by subtracting a zero-phase low-pass filtered copy
% (cut-off 0.7 Hz, below the heart rates of the records). The heart rate of ecg_0005 is about
% 79 bpm (1.3 Hz), that of ecg_0004 about 74 bpm.
rec = load('ecg_0005.mat');
fs = rec.fs; % 250 Hz
x = rec.data(2, :) - lp_filter_zero_phase(rec.data(2, :), 0.7 / fs); % lead 2, mV
t = (0 : numel(x) - 1) / fs; % s
ref = rec.ann_r(:)'; % expert R peaks
tol = round(0.150 * fs); % 150 ms, in samples
rec4 = load('ecg_0004.mat');
fs4 = rec4.fs; % 128 Hz
x4 = rec4.data(2, :) - lp_filter_zero_phase(rec4.data(2, :), 0.7 / fs4); % channel 2, units not documented
t4 = (0 : numel(x4) - 1) / fs4; % s
report = @(name, idx) report_scores(name, idx, ref, tol);

%% peak_det_simple and peak_det_amp_threshold: rejecting the small extrema
% Both detectors keep the extremum of each window of about one beat period at the expected rate
% `ff` (normalized by fs). Here the rate is set to 2 Hz, for a recording that may reach 120 bpm: the
% window is then shorter than the RR interval of ecg_0004 (about 810 ms), and a second extremum, the
% negative end of the large T wave, fits in each beat. `peak_det_amp_threshold` rejects the
% candidates below `th` = 0.5 of the largest candidate amplitude: the T-wave ends are about a fifth
% of the R amplitude, the R peaks above 0.8 of it.
[~, i_simple4] = peak_det_simple(x4, 2.0 / fs4, 2); % flag 2: the polarity of the larger extrema
[~, i_amp4] = peak_det_amp_threshold(x4, 2.0 / fs4, 0.5);
i_simple4 = i_simple4(:)'; i_amp4 = i_amp4(:)';
fprintf('ecg_0004, expected rate 2 Hz: peak_det_simple %d peaks, peak_det_amp_threshold %d peaks in %.1f s\n', ...
    numel(i_simple4), numel(i_amp4), t4(end));

% **Figure 1. An amplitude threshold removes the extrema of the T waves.** Channel 2 of ecg_0004 with
% the peaks of `peak_det_simple` (top) and `peak_det_amp_threshold` (bottom), both with an expected
% rate of 2 Hz. What to look for: on top, every beat has two peaks, the R peak and the end of the T
% wave; at the bottom only the R peaks remain.
figure('Position', [50 50 1400 600]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
runs = {i_simple4, 'peak\_det\_simple'; i_amp4, 'peak\_det\_amp\_threshold (th = 0.5)'};
axs = gobjects(1, 2);
for k = 1 : 2
    axs(k) = nexttile;
    idx = runs{k, 1};
    plot(t4, x4, 'Color', gray, 'LineWidth', 0.9); hold on
    plot(t4(idx), x4(idx), 'o', 'Color', red, 'MarkerSize', 9, 'LineWidth', 2);
    ylabel('amplitude (a.u.)');
    legend({'channel 2', sprintf('%s: %d peaks', runs{k, 2}, numel(idx))}, 'Location', 'northeast', 'Orientation', 'horizontal');
    grid on
end
linkaxes(axs, 'xy');
ylim(axs(1), [min(x4) - 0.1, max(x4) + 0.6]); % room for the legend
title(axs(1), 'ecg\_0004, channel 2, expected rate 2 Hz');
xlabel(axs(2), 'time (s)');
xlim(axs(2), [0 t4(end)]);

%% peak_det_adaptive_hr: a window that follows the heart rate
% `peak_det_adaptive_hr` runs the same search twice: first with the rough rate `ff`, then with a
% window of 0.8 local beat periods, the period being the smoothed RR interval of the first round. It
% is compared with `peak_det_simple` on lead 2 of ecg_0005 with a rough guess of 2 Hz, 1.5 times the
% true rate.
[~, i_simple] = peak_det_simple(x, 2.0 / fs, 2);
[~, i_adapt] = peak_det_adaptive_hr(x, 2.0, fs);
i_simple = i_simple(:)'; i_adapt = i_adapt(:)';
report('peak_det_simple, ff = 2 Hz', i_simple);
report('peak_det_adaptive_hr, ff = 2 Hz', i_adapt);

% **Figure 2. The adaptive window repairs a wrong rate guess.** 8 s of lead 2 with the peaks scored
% against the expert annotation: matched (green circles), false (red crosses) and missed (orange
% triangles). What to look for: with the window of a 2 Hz rate, `peak_det_simple` adds a false peak
% on most T waves; `peak_det_adaptive_hr` estimates the rate from its first round and keeps one peak
% per beat.
w = t >= 605.0 & t <= 613.0;
n1 = find(w, 1);
figure('Position', [50 50 1400 600]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
runs = {i_simple, 'peak\_det\_simple'; i_adapt, 'peak\_det\_adaptive\_hr'};
axs = gobjects(1, 2);
for k = 1 : 2
    axs(k) = nexttile;
    idx = runs{k, 1};
    plot_scored_peaks(t(w), x(w), idx(w(idx)) - n1 + 1, ref(w(ref)) - n1 + 1, tol);
    title(sprintf('%s, ff = 2 Hz', runs{k, 2}));
    ylabel('amplitude (mV)');
    legend({'ECG', 'detected, matched', 'detected, false', 'reference beat missed'}, 'Location', 'southeast', ...
        'Orientation', 'horizontal', 'FontSize', 9);
    grid on
end
linkaxes(axs, 'xy');
ylim(axs(1), [-0.95 0.35]); % mV: room for the legend
xlabel(axs(2), 'time (s)');
xlim(axs(2), [605 613]);

%% peak_det_pan_tompkins: adaptive thresholds
% The published detector (Pan and Tompkins, 1985) keeps running estimates of the signal and noise
% peak levels of its integrated signal, and its threshold lies between them, so it follows a change
% of the QRS amplitude; `peak_det_modified_pan_tompkins` uses one threshold for the whole record, a
% fraction of the largest envelope value. Both are run with their default (published) settings.
[~, i_pt, info] = peak_det_pan_tompkins(x, fs);
i_pt = i_pt(:)';
i_mpt = reshape(find(peak_det_modified_pan_tompkins(x, fs)), 1, []);
report('peak_det_pan_tompkins', i_pt);
report('peak_det_modified_pan_tompkins', i_mpt);

% **Figure 3. Adaptive thresholds follow the QRS amplitude.** Lead 2 of ecg_0005 from 390 to 398 s,
% where the beats shrink in a noisy stretch. Top: the ECG with the peaks of both detectors. Bottom:
% the integrated signal of `peak_det_pan_tompkins` with its detections and, at each of them, the
% threshold it passed. What to look for: the threshold falls with the beats, from about 11 to 4, so
% the three small beats at 393 to 395 s are detected; the fixed threshold of the modified detector,
% set by the largest beats of the record, misses them.
w = t >= 390.0 & t <= 398.0;
d = info.detections(:)';
k = find(w(d));
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t(w), x(w), 'Color', gray, 'LineWidth', 0.9); hold on
plot(t(i_pt(w(i_pt))), x(i_pt(w(i_pt))), 'o', 'Color', red, 'MarkerSize', 10, 'LineWidth', 2);
plot(t(i_mpt(w(i_mpt))), x(i_mpt(w(i_mpt))) - 0.08, '^', 'Color', green, 'MarkerFaceColor', green, 'MarkerSize', 9);
ylabel('amplitude (mV)');
ylim([-0.75 0.55]); % mV: room for the legend
title('ecg\_0005, lead 2: Pan-Tompkins with adaptive and with fixed thresholds');
legend({'lead 2', 'peak\_det\_pan\_tompkins', 'peak\_det\_modified\_pan\_tompkins (marker below the peak)'}, ...
    'Location', 'northeast', 'Orientation', 'horizontal', 'FontSize', 9);
grid on
ax2 = nexttile;
plot(t(w), info.integrated(w), 'Color', blue, 'LineWidth', 1.2); hold on
plot(t(d(k)), info.integrated(d(k)), 'o', 'Color', red, 'MarkerSize', 10, 'LineWidth', 2);
plot(t(d(k)), info.thresholds(k, 1), '_', 'Color', 'k', 'MarkerSize', 30, 'LineWidth', 2.5);
ylabel('integrated signal (mV^2/s^2)');
xlabel('time (s)');
legend({'integrated signal', 'detections', 'threshold passed'}, 'Location', 'northeast', 'Orientation', 'horizontal', 'FontSize', 9);
grid on
linkaxes([ax1 ax2], 'x');
xlim(ax2, [390 398]);

%% peak_det_matched_filter_robust: no threshold, adaptive passes
% The ECG is correlated with a template (the QRS complex of the first annotated beat, +/- 50 ms) and
% the R peaks are the maxima of the output within +/- half a beat period at the maximum rate `fmax`,
% with no amplitude threshold, so that a few large artefacts do not hide the beats. The window must
% then match the heart rate: with `fmax` = 1.8 Hz it is shorter than the RR interval, and a second
% pass (`itr` = 2) resets it from the median RR interval of the first.
half = round(0.050 * fs); % +/- 50 ms
template = x(ref(1) - half : ref(1) + half);
[pk_1, r_mf] = peak_det_matched_filter_robust(x, fs, template, 1.8, 1);
pk_2 = peak_det_matched_filter_robust(x, fs, template, 1.8, 2);
i_rb1 = reshape(find(pk_1), 1, []); i_rb2 = reshape(find(pk_2), 1, []);
report('peak_det_matched_filter_robust, 1 pass', i_rb1);
report('peak_det_matched_filter_robust, 2 passes', i_rb2);

% **Figure 4. A second pass adapts the window.** The matched filter output on lead 2 from 19 to 27 s,
% with the peaks of one pass (red circles) and of two passes (green crosses). What to look for: with
% one pass, the window of a 1.8 Hz rate lets the small output bumps of some T waves (20.7 and
% 23.7 s) be maxima of their windows; the second pass, with the window of the measured rate, keeps
% only the beats.
w = t >= 19.0 & t <= 27.0;
figure('Position', [50 50 1400 400]);
plot(t(w), r_mf(w), 'Color', blue, 'LineWidth', 1.2); hold on
plot(t(i_rb1(w(i_rb1))), r_mf(i_rb1(w(i_rb1))), 'o', 'Color', red, 'MarkerSize', 11, 'LineWidth', 2);
plot(t(i_rb2(w(i_rb2))), r_mf(i_rb2(w(i_rb2))), 'x', 'Color', green, 'MarkerSize', 10, 'LineWidth', 2.2);
xlabel('time (s)');
ylabel('output (mV^2)');
title('ecg\_0005, lead 2: peak\_det\_matched\_filter\_robust, fmax = 1.8 Hz');
xlim([19 27]);
legend({'matched filter output', '1 pass', '2 passes'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on

%% peak_det_matched_filter_segment: a template cut from the ECG, and the RR correction
% The template is given by its first and last samples in the ECG (here the +/- 50 ms around the
% first annotated R peak). The power envelope of the matched filter output is smoothed over `wlen` =
% 50 ms, its maxima are searched at the expected rate of 1.5 Hz, and the RR intervals farther than
% `PP_diff_th` = 200 ms from their running median over 5 beats are replaced by the median (a missed
% or an extra beat changes an RR interval by hundreds of milliseconds).
[rr_corrected, rr_raw, i_seg] = peak_det_matched_filter_segment(x, ref(1) - half, ref(1) + half, 'median', ...
    round(0.050 * fs), 5, round(0.200 * fs), 1.5, fs, 0);
i_seg = i_seg(:)'; rr_corrected = rr_corrected(:)'; rr_raw = rr_raw(:)';
report('peak_det_matched_filter_segment', i_seg);
fprintf('peak_det_matched_filter_segment: %d RR intervals corrected\n', sum(rr_corrected ~= rr_raw));

% **Figure 5. The RR correction repairs the RR series, not the peaks.** Top: lead 2 from 338 to
% 347 s, where the heart rate is a little slower (RR about 790 ms) and the search window of a 1.5 Hz
% rate (about 670 ms) lets a second envelope bump, on the small positive wave after each QRS,
% through. Bottom: the RR intervals over the 15 min, detected (grey) and corrected (red). What to look
% for: the extra peaks split RR intervals into short pairs; isolated ones (near 112, 316 and 397 s,
% and the long interval at 474 s) differ from the running median by more than 200 ms and are
% replaced by it. In the runs of extra peaks (118 to 122 s and 339 to 346 s) the running median of 5
% beats is itself made of short intervals, and the correction cannot repair them; the peaks are never
% moved.
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
w = t >= 338.0 & t <= 347.0;
plot(t(w), x(w), 'Color', gray, 'LineWidth', 0.9); hold on
plot(t(i_seg(w(i_seg))), x(i_seg(w(i_seg))), 'o', 'Color', red, 'MarkerSize', 10, 'LineWidth', 2);
xlim([338 347]);
ylim([-0.65 0.35]); % mV: room for the legend
xlabel('time (s)');
ylabel('amplitude (mV)');
title('ecg\_0005, lead 2: peak\_det\_matched\_filter\_segment, expected rate 1.5 Hz');
legend({'lead 2', 'peak\_det\_matched\_filter\_segment'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on
nexttile;
plot(t(i_seg(2 : end)), rr_raw / fs * 1000.0, '.-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'MarkerSize', 8); hold on
plot(t(i_seg(2 : end)), rr_corrected / fs * 1000.0, '.-', 'Color', red, 'LineWidth', 1, 'MarkerSize', 8);
xlim([0 t(end)]);
xlabel('time (s)');
ylabel('RR interval (ms)');
legend({'RR intervals, detected', 'RR intervals, corrected'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on

%% peak_det_top_local_maxima and peak_det_intermed: the largest maxima and the T waves
% On lead 1 of ecg_0005, from 601 to 623 s (the annotated segment): `peak_det_top_local_maxima`
% returns the 5 largest local maxima, each the largest sample over +/- 0.6 s (about one beat period,
% so that each one is an R peak). `peak_det_intermed` searches, in each interval between consecutive
% annotated R peaks, the dominant peak, with a minimum distance of 0.48 s between candidates (about
% two thirds of the RR interval); in this lead the T waves are inverted, so negative peaks are
% searched (flag 0), interval by interval (method 0). The result is compared with the T-wave peaks
% annotated by the expert (`ann_t`).
n0 = round(601.0 * fs); n_end = round(623.0 * fs);
seg = rec.data(1, n0 + 1 : n_end);
x1 = seg - lp_filter_zero_phase(seg, 0.7 / fs); % lead 1, mV
t1 = (0 : numel(x1) - 1) / fs + 601.0; % s
ref1 = ref - n0;
ref1 = ref1(ref1 >= 1 & ref1 <= numel(x1));
top = find(peak_det_top_local_maxima(x1, round(0.6 * fs), 5));
fprintf('5 largest local maxima at (s): %s\n', strtrim(sprintf('%.2f ', t1(top))));
r_train = zeros(1, numel(x1));
r_train(ref1) = 1;
inter = peak_det_intermed(x1, r_train, round(0.48 * fs), 1, 0, 0);
i_t = find(inter);
i_t = i_t(i_t > ref1(1)); % the peaks after the first R peak
r_before = arrayfun(@(v) ref1(find(ref1 < v, 1, 'last')), i_t); % the R peak preceding each T wave
ann_t = rec.ann_t(:)' - n0;
ann_t = ann_t(ann_t >= 1 & ann_t <= numel(x1));
fprintf('%d T waves, median R-T distance %.0f ms (expert annotation: %.0f ms)\n', numel(i_t), ...
    median(i_t - r_before) / fs * 1000, median(ann_t - ref1(1 : numel(ann_t))) / fs * 1000);

% **Figure 6. The largest maxima, and the waves between the beats.** Lead 1 of ecg_0005 over the 22 s
% of the annotated segment, with the expert R peaks and T waves, the 5 largest local maxima and the
% T waves found by `peak_det_intermed`. What to look for: the 5 maxima are R peaks; the expert marks
% each R peak a few milliseconds early, on the upstroke of the QRS; the T waves of `peak_det_intermed`
% coincide with the expert ones, about 290 ms after each R peak.
figure('Position', [50 50 1400 450]);
plot(t1, x1, 'Color', gray, 'LineWidth', 0.9); hold on
plot(t1(ref1), x1(ref1), 'x', 'Color', 'k', 'MarkerSize', 10, 'LineWidth', 1.5);
plot(t1(top), x1(top), 'o', 'Color', red, 'MarkerSize', 13, 'LineWidth', 2);
plot(t1(ann_t), x1(ann_t), '^', 'Color', green, 'MarkerFaceColor', green, 'MarkerSize', 9);
plot(t1(i_t), x1(i_t), 's', 'Color', purple, 'MarkerSize', 11, 'LineWidth', 2);
xlim([601 623]);
ylim([min(x1) - 0.05, max(x1) + 0.35]); % mV: room for the legend
xlabel('time (s)');
ylabel('amplitude (mV)');
title('ecg\_0005, lead 1: peak\_det\_top\_local\_maxima and peak\_det\_intermed');
legend({'lead 1', 'expert R peaks', '5 largest local maxima', 'expert T waves', 'T waves (peak\_det\_intermed)'}, ...
    'Location', 'northeast', 'NumColumns', 5, 'FontSize', 9);
grid on

%% Things to try
%
% * Set the expected rate of Figures 1 and 5 to 1.3 Hz, the heart rate of the records.
% * Run `peak_det_pan_tompkins` with its third output on a noisier record and look at the beats
%   found by searchback (`info.searchback`).

function report_scores(name, idx, ref, tol)
% Print the number of peaks and the scores against the annotated beats of ecg_0005
[se, ppv] = se_ppv(idx, ref, tol);
fprintf('%40s: %d peaks in 15 min; annotated beats: Se %.1f %%, PPV %.1f %%\n', name, numel(idx), se, ppv);
end

function plot_scored_peaks(t, x, det, ref, tol)
% Plot x against t with the detections det scored against ref: matched (o), false (x), missed (v)
[matched, false_det, missed] = score_beats(det, ref, tol);
plot(t, x, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on
plot([NaN t(matched)], [NaN x(matched)], 'o', 'Color', [0.17 0.63 0.17], 'MarkerSize', 9, 'LineWidth', 1.8);
plot([NaN t(false_det)], [NaN x(false_det)], 'x', 'Color', [0.84 0.15 0.16], 'MarkerSize', 10, 'LineWidth', 2.2);
plot([NaN t(missed)], [NaN x(missed)], 'v', 'Color', [1 0.5 0.05], 'MarkerFaceColor', [1 0.5 0.05], 'MarkerSize', 10);
end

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
