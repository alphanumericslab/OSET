% example_peak_det_two_stage_matched_filter - Fetal R-peak detection by wide
%   and narrow matched filters (two stages) on a maternal-fetal ECG mixture.
%
% Revision History:
%   2019: First release (testTwoStageMatchedFilterPeakDetector)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/ecg/example_peak_det_two_stage_matched_filter.py
%   2026: Rewritten as a tutorial: each step of the method (the two
%       envelopes and their product, the RR smoothing, the correction
%       rules) on readable windows, scored against the R peaks of the fetal
%       source within 50 ms.
%   2026: Renamed from test_peak_det_two_stage_matched_filter (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Fetal R-peak detection by wide and narrow matched filters (two stages) on a maternal-fetal mixture
% In an abdominal ECG the fetal beats are small and buried in noise (and in the maternal ECG, which
% is removed beforehand or detected separately). `peak_det_two_stage_matched_filter` detects them in
% three steps:
%
% # two matched filters, one with a wide template (the whole fetal QRS complex) and one with a
%   narrow template (its sharp R wave), each followed by a power envelope; the product of the two
%   envelopes is large only where both templates match, and its local maxima at the expected fetal
%   rate are the R peaks;
% # the RR intervals are smoothed by a running median, and the intervals far from it are replaced
%   (a corrected RR series for heart-rate analysis);
% # rules on the change of RR from one beat to the next move misplaced peaks, delete extra peaks
%   and insert missing ones.
%
% Record (datasets/sample-data): channel 2 of `fetal_ecg_0002` (five abdominal channels, 300 s at
% 1000 Hz, units not documented), the record of the legacy example; its maternal beats are not
% visible, and channel 2 is the one with the lowest fetal signal-to-noise ratio. It comes with the
% fetal ECG source signal separated from the mixture; the R peaks of this clean source, detected by
% `peak_det_likelihood_long_recs`, are the reference (an automatic reference, not expert
% annotations). The detections are scored within 50 ms (not the 150 ms of ANSI/AAMI EC57 for adult
% ECG: the fetal RR interval is about 480 ms, so 150 ms would accept a detection a third of a beat
% away).
%
% What to look for: the product of the envelopes finds the beats that one envelope alone misses,
% and times them more precisely; the RR smoothing repairs the RR series, not the peaks; the rules
% repair isolated errors but not a run of irregular beats.

clear
close all
clc

%% Data and reference
% The reference R peaks are detected on the fetal source by `peak_det_likelihood_long_recs` in
% 10 s segments with 1 s of padding (its usual setting for long records). Channel 2 is zero in its
% last 2 s (the end of the recording), so the reference beats there are left out of the scores.
rec = load('fetal_ecg_0002.mat');
fs = rec.fs; % 1000 Hz
x = rec.data(2, :); % channel 2, units not documented
source = rec.fetal_ecg_source(1, :); % fetal ECG source, units not documented
N = numel(x);
t = (0 : N - 1) / fs; % s
[~, ~, ref_all] = peak_det_likelihood_long_recs(source, fs, 10.0, 1.0);
ref_all = ref_all(:)';
last_sample = find(x ~= 0, 1, 'last'); % the last non-zero sample of channel 2
ref = ref_all(ref_all <= last_sample);
tol = round(0.050 * fs); % 50 ms, in samples
fprintf('fetal_ecg_0002, channel 2: %.0f s at %.0f Hz, zero after %.2f s\n', N / fs, fs, t(last_sample));
fprintf('reference: %d fetal R peaks on the source (median RR %.0f ms, %.1f bpm); %d before the end of channel 2 are scored\n', ...
    numel(ref_all), median(diff(ref_all)) / fs * 1000.0, 60.0 * fs / median(diff(ref_all)), numel(ref));

% **Figure 1. The fetal beats are barely above the noise (15 to 18 s).** Top: channel 2 with the
% reference fetal R peaks (green bars). Bottom: the fetal source, where the same beats are clear.
% What to look for: in channel 2 the fetal R waves are spikes of about 2 to 4 a.u. in noise of
% about 1 a.u.; some noise spikes, such as the one at 17.37 s, are as large as the beats, so a
% threshold on the amplitude alone cannot separate them.
green = [0.17 0.63 0.17];
w = t >= 15.0 & t <= 18.0;
rw = ref(w(ref));
figure('Position', [50 50 1400 600]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
hs = plot(t(w), x(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
hv = plot([t(rw); t(rw)], repmat([min(x(w)); max(x(w))], 1, numel(rw)), 'Color', [green 0.35], 'LineWidth', 3);
ylabel('amplitude (a.u.)');
title('fetal\_ecg\_0002: an abdominal channel and the fetal source');
legend([hs hv(1)], {'channel 2 (abdominal ECG)', 'reference fetal R peaks'}, 'Location', 'northeast', 'Orientation', 'horizontal');
ax2 = nexttile;
plot(t(w), source(w), 'Color', [0.12 0.47 0.71], 'LineWidth', 0.9); hold on
plot(t(rw), source(rw), 'o', 'Color', green, 'MarkerSize', 9, 'LineWidth', 2);
ylabel('amplitude (a.u.)');
xlabel('time (s)');
legend({'fetal ECG source', 'reference fetal R peaks'}, 'Location', 'northeast', 'Orientation', 'horizontal');
for a = [ax1 ax2]
    yl = ylim(a);
    ylim(a, [yl(1), yl(2) + 0.3 * diff(yl)]); % room for the legend
    grid(a, 'on');
end
linkaxes([ax1 ax2], 'x');
xlim(ax2, [15 18]);

%% The two templates
% Both templates are cut from one fetal beat of channel 2 (the beat at 23.57 s, samples 23538 to
% 23599 in MATLAB numbering) and time-reversed, which makes them the impulse responses of the
% matched filters: the wide one (62 ms) covers the whole fetal QRS complex, the narrow one (25 ms)
% its sharp R wave. The parameters, each with its reason:
%
% * `wide_wlen` = 30 ms and `narrow_wlen` = 10 ms: the power-envelope windows, about half the
%   length of each template, so that each match gives one smooth bump;
% * `average_peak_det_rate` = 2.2 Hz: a little above the fetal heart rate (about 2.1 Hz,
%   126 bpm), since the search window spans one beat period at this rate;
% * `PP_diff_wlen` = 5 beats and `type` = 'median': each RR interval is compared with the running
%   median of 5 beats;
% * `PP_diff_th` = 100 ms (100 samples): about a fifth of the fetal RR interval, well above its
%   normal beat-to-beat variation (about 10 ms) and below the change made by a missed or an extra
%   beat.
wide_start = 23538; wide_stop = 23599; % template bounds (samples)
narrow_start = 23554; narrow_stop = 23578;
wide_matched_template = flip(x(wide_start : wide_stop)); % time-reversed
narrow_matched_template = flip(x(narrow_start : narrow_stop));
wide_wlen = round(0.03 * fs); % samples (30 ms)
narrow_wlen = round(0.01 * fs); % samples (10 ms)
average_peak_det_rate = 2.2; % Hz
PP_diff_wlen = 5; % beats
PP_diff_th = 100; % samples (100 ms)
flgDbg = 0; % 1 plots the RR series and the peaks after each correction rule

% **Figure 2. The templates.** Left: 0.4 s around the template beat, with the wide (orange) and
% narrow (purple) spans. Right: the two impulse responses. What to look for: the narrow template is
% the steepest part of the wide one; the wide template also contains the slower Q and S waves.
orange = [1 0.5 0.05]; purple = [0.58 0.4 0.74]; blue = [0.12 0.47 0.71]; red = [0.84 0.15 0.16];
figure('Position', [50 50 1400 400]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
nexttile([1 2]);
w = t >= 23.37 & t <= 23.77;
plot(t(w), x(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 1); hold on
yl = [min(x(w)) max(x(w))];
patch(t([wide_start wide_stop wide_stop wide_start]), yl([1 1 2 2]), orange, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
patch(t([narrow_start narrow_stop narrow_stop narrow_start]), yl([1 1 2 2]), purple, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
xlabel('time (s)');
ylabel('amplitude (a.u.)');
title('fetal\_ecg\_0002, channel 2: the fetal beat cut as templates');
legend({'channel 2', 'wide template (62 ms)', 'narrow template (25 ms)'}, 'Location', 'northeast');
xlim([23.37 23.77]);
grid on
nexttile;
plot((0 : numel(wide_matched_template) - 1) / fs * 1000.0, wide_matched_template, '-', 'Color', orange, 'LineWidth', 2); hold on
plot(((0 : numel(narrow_matched_template) - 1) + wide_stop - narrow_stop) / fs * 1000.0, narrow_matched_template, ...
    '-', 'Color', purple, 'LineWidth', 2);
xlabel('time (ms)');
ylabel('amplitude (a.u.)');
title('Impulse responses (time-reversed templates)');
legend({sprintf('wide (%d samples)', numel(wide_matched_template)), ...
    sprintf('narrow (%d samples)', numel(narrow_matched_template))}, 'Location', 'northwest');
grid on

%% Step 1: two envelopes and their product
% `peak_det_two_stage_matched_filter` computes the power envelope of each matched filter with
% `peak_det_matched_filter_pwr_env`; this function is called here with the same arguments to show
% the two envelopes, and its own detections (one envelope alone) are scored for comparison.
[multi_matched_peaks_indexes, PeakToPeak_corrected, peak_location_cdi, PeakToPeak_corrected_Rule] = ...
    peak_det_two_stage_matched_filter(x, wide_matched_template, narrow_matched_template, 'median', wide_wlen, ...
    narrow_wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, flgDbg);
multi_matched_peaks_indexes = multi_matched_peaks_indexes(:)';
peak_location_cdi = peak_location_cdi(:)';
[~, ~, peaks_wide, env_wide] = peak_det_matched_filter_pwr_env(x, wide_matched_template, 'median', wide_wlen, ...
    PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs);
[~, ~, peaks_narrow, env_narrow] = peak_det_matched_filter_pwr_env(x, narrow_matched_template, 'median', narrow_wlen, ...
    PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs);
peaks_wide = peaks_wide(:)'; peaks_narrow = peaks_narrow(:)';
env_product = env_wide .* env_narrow;
steps = {'wide envelope alone', peaks_wide; 'narrow envelope alone', peaks_narrow; ...
    'product (step 1)', multi_matched_peaks_indexes; 'after the rules (step 3)', peak_location_cdi};
scores_stages = zeros(size(steps, 1), 4); % Se (%), PPV (%), mean and std of the timing error (ms)
for k = 1 : size(steps, 1)
    [name, idx] = steps{k, :};
    [se, ppv] = se_ppv(idx, ref, tol);
    [~, ~, ~, err] = score_beats(idx, ref, tol);
    err = err / fs * 1000.0;
    scores_stages(k, :) = [se, ppv, mean(err), std(err, 1)];
    fprintf('%25s: %d peaks; Se %.1f %%, PPV %.1f %%, timing error %+.1f +/- %.1f ms\n', name, numel(idx), se, ppv, ...
        mean(err), std(err, 1));
end

% **Figure 3. Each envelope fails where the other succeeds; their product does not.** Two 2.5 s
% windows, one per column; from top to bottom: channel 2 with the reference fetal R peaks (green
% bars), the wide envelope, the narrow envelope and their product, each with its own detections
% (red circles). What to look for: left, the wide envelope peaks on a slow noise bump at 32.5 s,
% 90 ms before the beat, while the narrow one is right; right, the narrow envelope peaks on a noise
% spike at 101.1 s, between two beats, while the wide one is right. In both, the product keeps the
% beat that both templates match.
windows = [31.5 34.0; 100.0 102.5];
rows = {'channel 2', x, multi_matched_peaks_indexes, [0.25 0.25 0.25]; ...
    'wide envelope', env_wide, peaks_wide, orange; ...
    'narrow envelope', env_narrow, peaks_narrow, purple; ...
    'product of the envelopes', env_product, multi_matched_peaks_indexes, blue};
figure('Position', [50 50 1400 1000]);
tiledlayout(4, 2, 'TileSpacing', 'compact');
for col = 1 : 2
    t1 = windows(col, 1); t2 = windows(col, 2);
    w = t >= t1 & t <= t2;
    rw = ref(w(ref));
    for row = 1 : 4
        [name, sig, idx, color] = rows{row, :};
        nexttile((row - 1) * 2 + col);
        hs = plot(t(w), sig(w), 'Color', color, 'LineWidth', 1); hold on
        hv = plot([t(rw); t(rw)], repmat([min(sig(w)); max(sig(w))], 1, numel(rw)), 'Color', [green 0.35], 'LineWidth', 3);
        if row > 1
            d = idx(w(idx));
            hd = plot(t(d), sig(d), 'o', 'Color', red, 'MarkerSize', 9, 'LineWidth', 2);
            legend([hs hv(1) hd], {name, 'reference fetal R peaks', 'detections'}, 'Location', 'northeast', ...
                'Orientation', 'horizontal', 'FontSize', 8);
            ylabel('envelope (a.u.)');
        else
            legend([hs hv(1)], {name, 'reference fetal R peaks'}, 'Location', 'northeast', 'Orientation', 'horizontal', ...
                'FontSize', 8);
            ylabel('amplitude (a.u.)');
            title(sprintf('fetal\\_ecg\\_0002, channel 2, %.1f to %.1f s', t1, t2));
        end
        yl = ylim;
        ylim([yl(1), yl(2) + 0.35 * diff(yl)]); % room for the legend
        xlim([t1 t2]);
        grid on
        if row == 4
            xlabel('time (s)');
        end
    end
end

% **Figure 4. The product times the beats more precisely.** The distribution of the timing error
% (detection minus reference R peak) of the matched beats, for each envelope alone and for their
% product. What to look for: the broad bump of the wide envelope has two maxima, and its peaks fall
% in two groups, about 10 ms early and 18 ms late; the narrow envelope and the product are within
% 10 ms of the reference, the product with the smallest bias and spread.
bins = -50.0 : 2.0 : 50.0; % ms (the 50 ms tolerance)
colors = {orange, purple, blue};
figure('Position', [50 50 1400 400]);
labels = cell(1, 3);
for k = 1 : 3
    [~, ~, ~, err] = score_beats(steps{k, 2}, ref, tol);
    histogram(err / fs * 1000.0, bins, 'DisplayStyle', 'stairs', 'LineWidth', 2, 'EdgeColor', colors{k}); hold on
    labels{k} = sprintf('%s: %+.1f +/- %.1f ms', steps{k, 1}, scores_stages(k, 3), scores_stages(k, 4));
end
xlabel('timing error, detection minus reference (ms)');
ylabel('number of beats');
title('fetal\_ecg\_0002, channel 2: timing error of the detected fetal R peaks');
legend(labels, 'Location', 'northeast');
grid on

%% Step 2: the RR smoothing
% Each RR interval of the step-1 peaks is compared with its running median over 5 beats; the
% intervals farther than 100 ms from it are replaced by the median (`PeakToPeak_corrected`). The
% peaks are not moved.
rr_step1 = diff(multi_matched_peaks_indexes);
n_replaced = sum(PeakToPeak_corrected(:)' ~= rr_step1);
fprintf('step 2: %d of %d RR intervals replaced by their running median\n', n_replaced, numel(rr_step1));

% **Figure 5. The RR smoothing repairs the RR series.** The RR intervals of the step-1 peaks (grey),
% after the smoothing (red) and of the reference (green). Top: the whole record; bottom: 205 to
% 225 s. What to look for: each wrong peak makes one RR interval too short and its neighbour too long
% (the grey spikes); the smoothing replaces them by the local median, close to the reference RR
% intervals, except in the run of irregular detections around 213 s.
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
spans = [0.0 300.0; 205.0 225.0];
for k = 1 : 2
    nexttile;
    plot(t(multi_matched_peaks_indexes(2 : end)), rr_step1 / fs * 1000.0, '.-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'MarkerSize', 10); hold on
    plot(t(multi_matched_peaks_indexes(2 : end)), PeakToPeak_corrected / fs * 1000.0, '.-', 'Color', red, 'LineWidth', 1, 'MarkerSize', 10);
    plot(t(ref(2 : end)), diff(ref) / fs * 1000.0, '-', 'Color', [green 0.8], 'LineWidth', 1.5);
    xlim(spans(k, :));
    ylabel('RR interval (ms)');
    legend({'RR intervals, step 1', 'RR intervals, smoothed (step 2)', 'RR intervals, reference'}, 'Location', 'northeast', 'Orientation', 'horizontal');
    grid on
    if k == 1
        ylim([0 1000]);
        title('fetal\_ecg\_0002, channel 2: RR intervals before and after the smoothing');
    else
        xlabel('time (s)');
    end
end

%% Step 3: the rule-based correction
% The rules look at the second difference of the peak times (the change of RR from one beat to the
% next), with T the mean RR interval: a peak displaced between two correct ones gives an
% alternating pattern and is moved to the midpoint of its neighbours; a peak with an incoming RR
% shorter than the previous one by more than T/5 and an outgoing RR below 0.8 T is deleted; a peak
% with an incoming RR longer than the previous one by more than T/2.5 and an outgoing RR above 1.2 T
% is replaced by two peaks at one and two thirds of the span. The corrected peaks are
% `peak_location_cdi`.
moved = setdiff(peak_location_cdi, multi_matched_peaks_indexes);
removed = setdiff(multi_matched_peaks_indexes, peak_location_cdi);
fprintf('step 3: %d peaks before the rules, %d after: %d removed, %d placed (moved or inserted)\n', ...
    numel(multi_matched_peaks_indexes), numel(peak_location_cdi), numel(removed), numel(moved));

% **Figure 6. What the rules repair, and what they do not.** Three windows of channel 2 with the
% reference fetal R peaks (green bars), the step-1 peaks (red circles) and the peaks after the rules
% (blue crosses). Left: a peak on a noise spike at 17.39 s is moved to the midpoint of its
% neighbours, onto the fetal beat at 17.55 s. Middle: an extra peak at 89.24 s is deleted. Right:
% around 213 s the fetal beats fade in channel 2 and several are missed in a row; the rules assume a
% regular rhythm and insert peaks at even spacing between the detections, which do not land on the
% beats.
windows = {16.4, 18.6, 'misplaced peak moved'; 88.2, 90.4, 'extra peak deleted'; ...
    211.8, 215.6, 'a run of errors: not repaired'};
figure('Position', [50 50 1400 450]);
tiledlayout(1, 8, 'TileSpacing', 'compact');
spans = {[1 2], [1 2], [1 4]};
for k = 1 : 3
    [t1, t2, name] = windows{k, :};
    nexttile(spans{k});
    w = t >= t1 & t <= t2;
    rw = ref(w(ref));
    d1 = multi_matched_peaks_indexes(w(multi_matched_peaks_indexes));
    d3 = peak_location_cdi(w(peak_location_cdi));
    hs = plot(t(w), x(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
    hv = plot([t(rw); t(rw)], repmat([min(x(w)); max(x(w))], 1, numel(rw)), 'Color', [green 0.35], 'LineWidth', 3);
    h1 = plot(t(d1), x(d1), 'o', 'Color', red, 'MarkerSize', 10, 'LineWidth', 2);
    h3 = plot(t(d3), x(d3), 'x', 'Color', blue, 'MarkerSize', 10, 'LineWidth', 2.2);
    xlim([t1 t2]);
    title(name);
    xlabel('time (s)');
    yl = ylim;
    ylim([yl(1), yl(2) + 0.3 * diff(yl)]); % room for the legend
    legend([hs hv(1) h1 h3], {'channel 2', 'reference', 'step 1', 'after the rules'}, 'Location', 'northeast', ...
        'NumColumns', 2, 'FontSize', 8);
    grid on
    if k == 1
        ylabel('amplitude (a.u.)');
    end
end

% **Figure 7. Each step adds to the detection.** Sensitivity (Se) and positive predictive value
% (PPV) of the fetal R peaks against the reference, within 50 ms, for each envelope alone, their
% product and the peaks after the rules. What to look for: the product alone scores about as well as
% either envelope (within 1 %), but it times the beats better (Figure 4); the rules then repair most
% of the remaining isolated errors (Se and PPV above 98 %). The beats that are still missed are in
% the run around 213 s and in the first second of the record, while the filters and the search
% start up.
figure('Position', [50 50 1400 400]);
hb = bar(1 : size(steps, 1), scores_stages(:, 1 : 2), 'grouped'); hold on
hb(1).FaceColor = blue; hb(2).FaceColor = orange;
for j = 1 : 2
    text(hb(j).XEndPoints, hb(j).YEndPoints, compose('%.1f', scores_stages(:, j)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 9);
end
set(gca, 'XTick', 1 : size(steps, 1), 'XTickLabel', steps(:, 1));
ylim([90 100.5]);
ylabel('Se, PPV (%)');
title('fetal\_ecg\_0002, channel 2: fetal R peaks against the reference (50 ms tolerance)');
legend({'Se', 'PPV'}, 'Location', 'northwest');
grid on

%% Things to try
%
% * Set `flgDbg = 1` to plot the RR series and the peaks after each correction rule.
% * Swap the templates for a beat cut elsewhere in the record, or lengthen the wide one to include
%   the fetal T wave, and compare Figure 7.
% * Run the detector on the other channels of `fetal_ecg_0002`, where the fetal beats are weaker.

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
