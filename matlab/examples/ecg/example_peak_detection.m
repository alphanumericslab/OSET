% example_peak_detection - R-peak detection by local maxima search, the
%   modified Pan-Tompkins algorithm and a matched filter.
%
% Revision History:
%   2006: First release (testPeakDetection)
%   2026: Renamed (snake_case); peak_det_local_search,
%       peak_det_modified_pan_tompkins and peak_det_matched_filter replace
%       PeakDetection, PeakDetection2 and PeakDetection3. Python twin:
%       python/examples/ecg/example_peak_detection.py
%   2026: Rewritten as a comparison of the three detectors: a clean ECG, a
%       15 min Holter ECG with the beats where they disagree, and large T
%       waves.
%   2026: Renamed from test_peak_detection (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% R-peak detection by local maxima search, the modified Pan-Tompkins algorithm and a matched filter
% Three classical R-peak detectors of OSET, compared on the same ECGs:
%
% * local maxima search (`peak_det_local_search`): the largest sample (or the smallest, for a
%   negative QRS) in each window of about one expected beat period;
% * the modified Pan-Tompkins algorithm (`peak_det_modified_pan_tompkins`): band-pass filter,
%   derivative, squaring and moving integration give an energy envelope, thresholded at a fixed
%   fraction of its maximum, with the refractory and T-wave rules of Pan and Tompkins (1985);
% * a matched filter (`peak_det_matched_filter`): the ECG correlated with a template beat,
%   thresholded at a fraction of its maximum, with one peak per window of the shortest expected
%   beat period.
%
% Records (datasets/sample-data): `ecg_0001` (20 s at 1 kHz, units not documented), the record of
% the legacy example, where the three detectors agree; lead 2 of `ecg_0005` (15 min Holter ECG at
% 250 Hz, QT database, in mV, with 30 beats annotated by an expert), where they disagree on a few
% beats; and channel 2 of `ecg_0004` (8.7 s at 128 Hz, units not documented), with T waves as large
% as the QRS complexes.
%
% What to look for: on clean beats the detectors agree within a few milliseconds; they differ on
% artefacts, low-amplitude beats, short RR intervals and large T waves, each for a reason that
% follows from how it works.

clear
close all
clc

names = {'local search', 'modified Pan-Tompkins', 'matched filter'};
colors = {[0.84 0.15 0.16], [0.17 0.63 0.17], [0.58 0.4 0.74]};
markers = {'v', 's', 'd'};
rowfind = @(p) reshape(find(p), 1, []); % sample indexes of a binary impulse train, as a row

%% A clean ECG (ecg_0001)
% The baseline wander is removed by subtracting a zero-phase low-pass filtered copy (cut-off 0.7 Hz,
% below the heart rate). The parameters are those of the legacy example: an expected rate `f` of
% 1 Hz for the local search (a little below the heart rate, about 72 bpm or 1.2 Hz, so that the
% search window of about one beat period at this rate holds one QRS complex); the default settings
% of the modified Pan-Tompkins detector; for the matched filter, the 100 samples (100 ms) around the
% largest absolute sample as template, a threshold of 0.2 times the maximum of the filter output and
% a maximum heart rate of 1.5 Hz (peaks at least 667 ms apart).
rec = load('ecg_0001.mat');
data = rec.data(1, :); % units not documented
fs = rec.fs; % 1000 Hz
t = (0 : numel(data) - 1) / fs; % s
f = 1; % Hz, expected heart rate of the local search
x = data - lp_filter_zero_phase(data, 0.7 / fs); % baseline wander removal
peaks1 = peak_det_local_search(x, f / fs); % binary impulse trains
peaks2 = peak_det_modified_pan_tompkins(x, fs);
[~, I] = max(abs(x));
peaks3 = peak_det_matched_filter(x, fs, x(I - 50 : I + 49), 0.2, 1.5);
idx1 = {rowfind(peaks1), rowfind(peaks2), rowfind(peaks3)}; % sample indexes
for k = 1 : 3
    d = idx1{k};
    if numel(d) == numel(idx1{1})
        dt = (d - idx1{1}) / fs * 1000.0;
    else
        dt = NaN;
    end
    fprintf('ecg_0001, %21s: %d peaks, median RR %.0f ms; largest offset from the local search %.0f ms\n', ...
        names{k}, numel(d), median(diff(d)) / fs * 1000.0, max(abs(dt)));
end

% **Figure 1. On a clean ECG the three detectors find the same beats.** The 20 s of ecg_0001 with
% the peaks of each detector (one row of markers per detector, under the ECG). What to look for:
% every QRS complex (negative on this lead) has one marker in each row, and no marker falls on a
% P or T wave.
figure('Position', [50 50 1400 450]);
plot_detector_rows(t, x, idx1, colors, markers);
xlim([0 t(end)]);
xlabel('time (s)');
ylabel('amplitude (a.u.)');
title('ecg\_0001, baseline removed: the R peaks of three detectors');
legend([{'ECG'}, cellfun(@(n, d) sprintf('%s (%d peaks)', n, numel(d)), names, idx1, 'UniformOutput', false)], ...
    'Location', 'northeast', 'NumColumns', 4);
grid on

% **Figure 2. They differ only in the timing, by a few milliseconds.** Three beats, +/- 40 ms around
% the R peak found by the local search, with the peaks of the three detectors on the ECG. What to
% look for: the local search and the Pan-Tompkins detector both mark the extreme sample of the QRS
% (the Pan-Tompkins detector looks for it within its envelope bump); the matched filter marks the
% sample where the template fits best, up to 4 ms away from the extremum.
off = abs(idx1{3} - idx1{1});
[~, o] = sort(-off);
beats = sort(o(1 : 3)); % the three beats with the largest offsets
figure('Position', [50 50 1400 400]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
sizes = [14 10 8];
axs = gobjects(1, 3);
for j = 1 : 3
    axs(j) = nexttile;
    b = beats(j);
    c = idx1{1}(b);
    w = abs((1 : numel(x)) - c) <= round(0.040 * fs);
    plot((t(w) - t(c)) * 1000.0, x(w), 'Color', [0.25 0.25 0.25], 'LineWidth', 1); hold on
    for k = 1 : 3
        d = idx1{k};
        plot((t(d(b)) - t(c)) * 1000.0, x(d(b)), markers{k}, 'Color', colors{k}, 'MarkerSize', sizes(k), 'LineWidth', 2);
    end
    title(sprintf('beat at %.3f s', t(c)));
    xlabel('time from the local-search peak (ms)');
    xlim([-40 40]);
    grid on
    if j == 1
        ylabel('amplitude (a.u.)');
        legend([{'ECG'}, names], 'Location', 'southwest', 'FontSize', 9);
    end
end
linkaxes(axs, 'y');

% **Figure 3. The RR intervals of the three detectors.** What to look for: the three series overlap;
% the RR intervals of the matched filter differ by a few milliseconds, the offsets of Figure 2.
figure('Position', [50 50 1400 400]);
for k = 1 : 3
    d = idx1{k};
    plot(t(d(2 : end)), diff(d) / fs * 1000.0, ['-' markers{k}], 'Color', colors{k}, 'MarkerSize', 7, 'LineWidth', 1.5); hold on
end
xlabel('time (s)');
ylabel('RR interval (ms)');
title('ecg\_0001: RR intervals of the three detectors');
legend(names, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on

%% A 15 min Holter ECG (ecg_0005, lead 2)
% The same three detectors on lead 2 of ecg_0005, with the baseline removed as above. The
% parameters, each with its reason: an expected rate of 1.3 Hz for the local search (the heart rate
% of the record, about 79 bpm); the default settings of the modified Pan-Tompkins detector; for the
% matched filter, the QRS complex of the first annotated beat (+/- 50 ms, about the QRS width) as
% template (the largest sample of a long record is often an artefact, not a beat), the threshold
% 0.2 of the legacy example and a maximum heart rate of 2 Hz (120 bpm, peaks at least 500 ms
% apart). The detections are scored against the 30 annotated beats (601.4 to 622.5 s) within
% 150 ms (ANSI/AAMI EC57), and the beats where the detectors disagree are listed: the groups of
% detections (closer than 150 ms to each other) not found exactly once by each detector.
rec5 = load('ecg_0005.mat');
fs5 = rec5.fs; % 250 Hz
x5_raw = rec5.data(2, :); % lead 2, mV
x5 = x5_raw - lp_filter_zero_phase(x5_raw, 0.7 / fs5); % baseline wander removal
t5 = (0 : numel(x5) - 1) / fs5; % s
ref5 = rec5.ann_r(:)'; % expert R peaks
tol5 = round(0.150 * fs5); % 150 ms, in samples
half5 = round(0.050 * fs5); % +/- 50 ms
template5 = x5(ref5(1) - half5 : ref5(1) + half5);
idx5 = {rowfind(peak_det_local_search(x5, 1.3 / fs5)), rowfind(peak_det_modified_pan_tompkins(x5, fs5)), ...
    rowfind(peak_det_matched_filter(x5, fs5, template5, 0.2, 2.0))};
counts_holter = cellfun(@numel, idx5);
for k = 1 : 3
    [se, ppv] = se_ppv(idx5{k}, ref5, tol5);
    fprintf('ecg_0005, %21s: %d peaks in 15 min; annotated beats: Se %.1f %%, PPV %.1f %%\n', names{k}, ...
        numel(idx5{k}), se, ppv);
end
[n_groups, ev_start, ev_found] = disagreements(idx5, tol5);
fprintf('%d beats, %d where the detectors disagree:\n', n_groups, numel(ev_start));
for e = 1 : numel(ev_start)
    fprintf('  %7.2f s: found by %s\n', t5(ev_start(e)), strjoin(names(ev_found{e}), ', '));
end

% **Figure 4. The RR series show where each detector errs.** The RR intervals of each detector over
% the 15 min (one panel per detector), with the beats where the detectors disagree (dotted lines).
% What to look for: the RR series is smooth where a detector finds every beat; an extra peak splits
% an RR interval into two short ones (a downward spike), a missed beat merges two into a long one
% (an upward spike) and a peak on the wrong wave gives a long interval next to a short one. The
% Pan-Tompkins series has spikes at 29, 394 and 474 s, the local search and the matched filter at
% 474 s; the two small steps of the Pan-Tompkins series at 718.6 and 818.9 s are peaks placed 80 ms
% early, inside the 150 ms tolerance.
figure('Position', [50 50 1400 800]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
axs = gobjects(1, 3);
for k = 1 : 3
    axs(k) = nexttile;
    d = idx5{k};
    hr = plot(t5(d(2 : end)), diff(d) / fs5 * 1000.0, '.-', 'Color', colors{k}, 'LineWidth', 0.8, 'MarkerSize', 8); hold on
    he = xline(t5(ev_start), 'k:', 'LineWidth', 1);
    ylabel('RR interval (ms)');
    legend([hr he(1)], {sprintf('%s, RR intervals', names{k}), 'detectors disagree'}, 'Location', 'northeast', 'Orientation', 'horizontal');
    grid on
end
linkaxes(axs, 'xy');
ylim(axs(1), [0 1700]);
xlim(axs(1), [0 t5(end)]);
title(axs(1), 'ecg\_0005, lead 2: RR intervals of the three detectors');
xlabel(axs(3), 'time (s)');

% **Figure 5. Why they disagree: three zoom-ins.** Lead 2 with the peaks of each detector (one row
% per detector, under the ECG). Left (27.5 to 30.5 s): a positive artefact spike at 28.96 s has the
% steep slopes of a QRS complex, so the energy envelope of the Pan-Tompkins detector exceeds its
% threshold there (an extra peak); the local search and the matched filter, which look for the
% negative QRS shape, ignore it. Middle (392 to 396 s): in a noisy stretch three beats are smaller
% than usual; their energy stays under the fixed threshold of the Pan-Tompkins detector (set by the
% largest beats of the record), so it misses them, while the other two keep one peak per beat.
% Right (472.5 to 475.5 s): the beats at 473.54 and 474.32 s come 772 ms after their predecessors,
% the normal RR interval; between them, at 473.84 s, a broad deflection (an artefact) is larger than
% the beat at 473.54 s. The local search keeps the larger extremum of its window, the artefact; so
% does the matched filter, which then also drops the beat at 474.32 s, 480 ms after the artefact and
% closer than its shortest beat period (500 ms, from its maximum rate of 2 Hz). The Pan-Tompkins
% detector finds both beats, and the artefact as well.
windows = [27.5 30.5; 392.0 396.0; 472.5 475.5];
titles = {'artefact spike', 'low-amplitude beats in noise', 'an artefact between two beats'};
figure('Position', [50 50 1400 500]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
axs = gobjects(1, 3);
for j = 1 : 3
    axs(j) = nexttile;
    w = t5 >= windows(j, 1) & t5 <= windows(j, 2);
    n1 = find(w, 1);
    plot_detector_rows(t5(w), x5(w), cellfun(@(d) d(w(d)) - n1 + 1, idx5, 'UniformOutput', false), colors, markers);
    xlim(windows(j, :));
    xlabel('time (s)');
    title(titles{j});
    grid on
end
ylabel(axs(1), 'amplitude (mV)');
legend(axs(1), [{'ECG'}, names], 'Location', 'northwest', 'NumColumns', 2, 'FontSize', 8);
yl = cell2mat(arrayfun(@(a) ylim(a), axs', 'UniformOutput', false));
set(axs, 'YLim', [min(yl(:, 1)) max(yl(:, 2))]);

%% T waves as large as the QRS complexes (ecg_0004, channel 2)
% The same settings on channel 2 of ecg_0004 (128 Hz), baseline removed: an expected rate of 1.3 Hz
% (the heart rate is about 74 bpm), the default Pan-Tompkins settings and, for the matched filter,
% the +/- 50 ms around the largest absolute sample as template and a maximum rate of 2 Hz.
rec4 = load('ecg_0004.mat');
fs4 = rec4.fs; % 128 Hz
x4_raw = rec4.data(2, :); % channel 2, units not documented
x4 = x4_raw - lp_filter_zero_phase(x4_raw, 0.7 / fs4);
t4 = (0 : numel(x4) - 1) / fs4; % s
[~, I4] = max(abs(x4));
half4 = round(0.050 * fs4);
idx4 = {rowfind(peak_det_local_search(x4, 1.3 / fs4)), rowfind(peak_det_modified_pan_tompkins(x4, fs4)), ...
    rowfind(peak_det_matched_filter(x4, fs4, x4(I4 - half4 : I4 + half4), 0.2, 2.0))};
counts_t_waves = cellfun(@numel, idx4);
for k = 1 : 3
    fprintf('ecg_0004, %21s: %d peaks in %.1f s\n', names{k}, numel(idx4{k}), t4(end));
end
[~, extra4] = score_beats(idx4{2}, idx4{1}, round(0.150 * fs4)); % no local-search peak within 150 ms
delay4 = arrayfun(@(e) e - idx4{1}(find(idx4{1} < e, 1, 'last')), extra4) / fs4 * 1000.0; % ms after the previous R peak
fprintf('ecg_0004: %d Pan-Tompkins peaks away from the R peaks, %.0f ms after them on average\n', numel(extra4), mean(delay4));

% **Figure 6. A large T wave can pass for a beat.** Channel 2 of ecg_0004 with the peaks of each
% detector. What to look for: the T waves are almost as large as the (negative) QRS complexes and
% as steep, so the energy envelope of the Pan-Tompkins detector has a second bump after each beat;
% its T-wave rule (a bump less than 360 ms after a beat with less than half its slope is dropped)
% does not apply, since the slope of these T waves is more than half that of the QRS, and the
% detector marks the extremum of the ECG in each bump: the negative end of each T wave, about
% 300 ms after the R peak. The local search (one extremum per beat period) and the matched filter
% (the QRS shape) are not affected.
figure('Position', [50 50 1400 450]);
plot_detector_rows(t4, x4, idx4, colors, markers);
xlim([0 t4(end)]);
xlabel('time (s)');
ylabel('amplitude (a.u.)');
title('ecg\_0004, channel 2: large T waves');
legend([{'ECG'}, cellfun(@(n, d) sprintf('%s (%d peaks)', n, numel(d)), names, idx4, 'UniformOutput', false)], ...
    'Location', 'northeast', 'NumColumns', 4);
grid on

%% Things to try
%
% * Add noise to `x` (e.g. `biosignal_noise_gen`) and compare the detectors again.
% * Lower the threshold `th` of the Pan-Tompkins detector on ecg_0005 (e.g. to 0.1) and look at the
%   beats at 393 to 395 s, and at the artefacts.
% * Raise the maximum rate of the matched filter to 2.5 Hz and look at the beat at 474.32 s.

function [n_groups, ev_start, ev_found] = disagreements(dets, tol)
% Groups of detections where the detectors of the cell array dets disagree. dets holds K vectors of
% sample indexes (one per detector). All the detections are sorted and chained into groups, two
% successive detections closer than tol samples being in the same group (one beat). n_groups: the
% number of groups; for each group not found exactly once by every detector, ev_start: its first
% sample, and ev_found: the sorted numbers of the detectors that found it.
idx = []; lab = [];
for k = 1 : numel(dets)
    idx = [idx, dets{k}(:)']; %#ok<AGROW>
    lab = [lab, k * ones(1, numel(dets{k}))]; %#ok<AGROW>
end
[idx, o] = sort(idx);
lab = lab(o);
starts = [1, find(diff(idx) > tol) + 1, numel(idx) + 1];
n_groups = numel(starts) - 1;
ev_start = []; ev_found = {};
for g = 1 : n_groups
    found = lab(starts(g) : starts(g + 1) - 1);
    if numel(found) ~= numel(dets) || numel(unique(found)) ~= numel(dets)
        ev_start(end + 1) = idx(starts(g)); %#ok<AGROW>
        ev_found{end + 1} = unique(found); %#ok<AGROW>
    end
end
end

function plot_detector_rows(t, x, dets, colors, markers)
% Plot x against t with the detections of each detector of dets as a row of markers below it. Row k
% (one per detector, top to bottom) has the marker markers{k} in colour colors{k} at the times
% t(dets{k}); the rows are spaced by 15 % of the range of x, so that the detections of all the
% detectors can be compared beat by beat.
lo = min(x); hi = max(x);
gap = 0.15 * (hi - lo);
plot(t, x, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
for k = 1 : numel(dets)
    d = dets{k};
    plot([NaN t(d)], [NaN, repmat(lo - k * gap, 1, numel(d))], markers{k}, 'Color', colors{k}, ...
        'MarkerFaceColor', colors{k}, 'MarkerSize', 9, 'LineStyle', 'none');
end
ylim([lo - (numel(dets) + 1) * gap, hi + 0.45 * (hi - lo)]); % room for the rows and the legend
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
