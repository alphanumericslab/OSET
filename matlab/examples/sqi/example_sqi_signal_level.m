% example_sqi_signal_level - Signal-level quality checks of a 12-lead ECG:
%   baseline slope, flat segments, stroke count and beat SNR.
%
%   A PTB-XL record and a degraded copy (baseline wander on lead I, lead V1
%   off for 2 s, muscle-like noise on V4) are checked lead by lead.
%
% Revision History:
%   2026: First release. Python twin: python/examples/sqi/example_sqi_signal_level.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Signal-level quality checks of a 12-lead ECG
% Before any interpretation, a 12-lead ECG is checked for recording problems, lead by lead:
%
% - sqi_baseline_slope: the slope (uV/s) of the baseline (cascaded sliding medians) in each window: a
%   strong baseline wander (breathing, movement) gives large slopes;
% - sqi_flat_segments: windows whose peak-to-peak range is below a few uV: a lead off, or a disconnected
%   electrode;
% - sqi_stroke_count: the number of up-and-down strokes higher than a minimum height per window: muscle noise
%   and electrode artifacts add many strokes to the few of the P, QRS and T waves;
% - sqi_beat_snr: the beat signal-to-noise ratio (dB): the power of the average beat over that of the
%   beat-to-beat residuals, at given R-peaks.
%
% The data are a PTB-XL record (ecg_0006, 12 leads, 10 s at 500 Hz), converted to uV, and a degraded copy with
% three typical problems: a strong baseline wander on lead I (a 0.4 Hz sinusoid of 800 uV), lead V1 off for 2 s
% (set to zero) and a muscle-like noise on V4 (uniform random noise of standard deviation 150 uV). A second
% part follows the checks over time on one lead of a 60-s PTB record (ecg_0009), degraded at known times by
% noise of growing power, a baseline jump and a lead off.
%
% What to look for: each check flags its problem on the degraded lead only: the baseline slope on I, the flat
% windows on V1, the strokes on V4; the beat SNR falls on all three. Over time, each check dips and recovers
% where its problem was injected, and the strokes and the beat SNR change monotonically with the injected SNR.
% Try smaller noise or wander amplitudes to see where each check stops seeing them.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data
% The 12 leads in uV (the record stores ADC units: physical value = (data - adc_zero) / adc_gain in mV), and
% the degraded copy. The noise is drawn from OSET's MATLAB-compatible uniform generator, seeded as MATLAB's
% rng(0), so that both languages use the same noise.
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rec = load('ecg_0006.mat');
fs = rec.fs;
x = 1000.0*(rec.data - rec.adc_zero(:))./rec.adc_gain(:); % mV -> uV
n = size(x, 2);
t = (0 : n - 1)/fs;
fprintf('%d leads, %d samples, fs = %g Hz\n', size(x, 1), n, fs);

wander_uv = 800.0; wander_hz = 0.4; % baseline wander of lead I: amplitude (uV), frequency (Hz)
off_start = 4.0; off_end = 6.0;     % lead V1 off between these times (s)
noise_std_uv = 150.0;               % standard deviation of the muscle-like noise of V4 (uV)
rng(0);
bad = x;
bad(1, :) = bad(1, :) + wander_uv*sin(2*pi*wander_hz*t);
bad(7, round(off_start*fs) + 1 : round(off_end*fs)) = 0.0;
bad(10, :) = bad(10, :) + noise_std_uv*sqrt(12.0)*(rand(1, n) - 0.5); % uniform noise with that std

%% Recording checks
% The checks run with explicit settings: 1-s windows and cascaded medians of 200 and 600 ms for the baseline
% (they remove the QRS complexes, then the P and T waves); 300-ms windows with a peak-to-peak range below
% 10 uV for a flat segment; strokes of at least 100 uV (1 mm at the standard 10 mm/mV) counted in 1-s windows.
names = {'original', 'degraded'};
records = {x, bad};
checks = zeros(2, 3); % max |slope| of I, flat windows of V1, strokes per s of V4, for the figure
for k = 1 : 2
    y = records{k};
    slope = sqi_baseline_slope(y, fs, 'window_s', 1.0, 'median_ms', [200, 600]);
    flat = sqi_flat_segments(y, fs, 'window_ms', 300, 'flat_range', 10.0);
    strokes = sqi_stroke_count(y, fs, 'min_stroke', 100.0, 'window_s', 1.0);
    checks(k, :) = [max(abs(slope(1, :))), sum(flat(7, :)), mean(strokes(10, :))];
    fprintf('%s: max |baseline slope| (uV/s) I %.0f; flat windows V1 %d; strokes per s V4 %.1f\n', ...
        names{k}, max(abs(slope(1, :))), sum(flat(7, :)), mean(strokes(10, :)));
end

%% Beat SNR
% The R-peaks are detected once on the original record (peak_det_likelihood, all leads), and the beat SNR
% is measured on both records at the same beats, with windows of 250 ms before and 450 ms after each R peak.
% The baseline of the beat SNR input is not removed here, so that the wander of lead I shows.
[~, ~, r] = peak_det_likelihood(x, fs); % consensus R-peaks (1-based)
[snr_x, n_beats] = sqi_beat_snr(x, r, fs, 'pre_ms', 250, 'post_ms', 450);
snr_bad = sqi_beat_snr(bad, r, fs, 'pre_ms', 250, 'post_ms', 450);
fprintf('%d R-peaks, first at sample %d (1-based); beats used: %d\n', numel(r), r(1), n_beats(1));
fprintf('%-23s%s\n', 'lead', sprintf(' %5s', leads{:}));
fprintf('beat SNR (dB), original%s\n', sprintf(' %5.1f', snr_x));
fprintf('beat SNR (dB), degraded%s\n', sprintf(' %5.1f', snr_bad));

%% The degraded leads
% Each panel shows one degraded lead (colour) drawn over the original (black), with the value of the check that
% flags it before and after the degradation, and its beat SNR: the point is that each recording problem is
% caught by the check made for it.
o = checks(1, :); d = checks(2, :);
titles = {sprintf('Lead I, baseline wander: largest |baseline slope| %.0f -> %.0f uV/s; beat SNR %.1f -> %.1f dB', ...
    o(1), d(1), snr_x(1), snr_bad(1)), ...
    sprintf('Lead V1, off from 4 to 6 s: flat 300-ms windows %d -> %d; beat SNR %.1f -> %.1f dB', ...
    o(2), d(2), snr_x(7), snr_bad(7)), ...
    sprintf('Lead V4, muscle-like noise: strokes per second %.1f -> %.1f; beat SNR %.1f -> %.1f dB', ...
    o(3), d(3), snr_x(10), snr_bad(10))};
colors = [0.12 0.47 0.71; 1.00 0.50 0.05; 0.84 0.15 0.16];
figure('Position', [50 50 1400 900]);
colororder(gcf, line_colors);
shown = [1, 7, 10];
for i = 1 : 3
    subplot(3, 1, i);
    plot(t, x(shown(i), :), 'k', 'LineWidth', 0.7);
    hold on
    plot(t, bad(shown(i), :), 'Color', [colors(i, :) 0.8], 'LineWidth', 1.0);
    ylabel(sprintf('%s (uV)', leads{shown(i)}));
    title(titles{i}, 'FontSize', 10, 'FontWeight', 'normal');
    legend('original', 'degraded', 'Location', 'northeastoutside');
    xlim([0 t(end)]);
end
xlabel('time (s)');

%% Quality over time: a record with known degradations
% The checks work window by window, so each one is also a time series that follows the quality of the
% recording. To see it, one lead of a longer record (lead II of the PTB record ecg_0009, 60 s at 1000 Hz,
% converted from mV to uV) is degraded at known times, so that the ground truth is known:
%
% - 0 to 8 s: clean;
% - 8 to 32 s: uniform white noise of growing power, in four 6-s steps at signal-to-noise ratios (SNR) of
%   30, 20, 10 and 0 dB (noise power relative to the power of the clean lead);
% - 32 to 38 s: clean;
% - 38 to 44 s: a baseline jump of 3000 uV at 38 s that relaxes back with a time constant of 1 s
%   (an electrode pop, or a movement);
% - 47 to 51 s: lead off (set to zero);
% - 51 to 60 s: clean again (recovery).
%
% The noise is drawn from the same MATLAB-compatible uniform generator, seeded as rng(0).
rec2 = load('ecg_0009.mat');
fs2 = rec2.fs;
clean = 1000.0*rec2.data(2, :); % lead II, mV -> uV
n2 = numel(clean);
t2 = (0 : n2 - 1)/fs2;
p_signal = var(clean, 1); % power of the clean lead (uV^2): the reference of the injected SNR
noise_steps = [8.0 14.0 30.0; 14.0 20.0 20.0; 20.0 26.0 10.0; 26.0 32.0 0.0]; % start, end (s), SNR (dB)
jump_at = 38.0; jump_uv = 3000.0; jump_tau = 1.0; % baseline jump: time (s), height (uV), relaxation time constant (s)
jump_end = 44.0;                                  % end of the shaded jump segment (s): six time constants
off2_start = 47.0; off2_end = 51.0;               % lead off (s)
rng(0);
unit_noise = sqrt(12.0)*(rand(1, n2) - 0.5); % uniform noise of unit standard deviation
snr_true = inf(1, n2);                       % injected SNR per sample (dB; inf where no noise)
y2 = clean;
for k = 1 : size(noise_steps, 1)
    seg = (t2 >= noise_steps(k, 1)) & (t2 < noise_steps(k, 2));
    y2(seg) = y2(seg) + sqrt(p_signal/10^(noise_steps(k, 3)/10))*unit_noise(seg);
    snr_true(seg) = noise_steps(k, 3);
end
after = t2 >= jump_at;
y2(after) = y2(after) + jump_uv*exp(-(t2(after) - jump_at)/jump_tau);
y2((t2 >= off2_start) & (t2 < off2_end)) = 0.0;
fprintf('lead II: %d samples, fs = %g Hz, clean power %.0f uV^2 (rms %.0f uV)\n', n2, fs2, p_signal, sqrt(p_signal));

% The degraded segments, for the shading of the figures
% start, end (s), label, colour (RGB), opacity: the noise steps darker as the SNR falls
segments = struct('s0', {}, 's1', {}, 'name', {}, 'color', {}, 'alpha', {});
for k = 1 : size(noise_steps, 1)
    segments(end + 1) = struct('s0', noise_steps(k, 1), 's1', noise_steps(k, 2), ...
        'name', sprintf('noise %g dB', noise_steps(k, 3)), 'color', [0.839 0.153 0.157], 'alpha', 0.08 + 0.08*(k - 1)); %#ok<SAGROW>
end
segments(end + 1) = struct('s0', jump_at, 's1', jump_end, 'name', 'baseline jump', 'color', [1.000 0.498 0.055], 'alpha', 0.2);
segments(end + 1) = struct('s0', off2_start, 's1', off2_end, 'name', 'lead off', 'color', [0.498 0.498 0.498], 'alpha', 0.25);

figure('Position', [50 50 1400 400]);
plot(t2, y2, 'k', 'LineWidth', 0.5);
xlim([0 t2(end)]);
shade(gca, segments, true);
xlabel('time (s)');
ylabel('lead II (uV)');
title({'Lead II with injected degradations (shaded): growing noise, a baseline jump, a lead off', ''}, ...
    'FontWeight', 'normal');
% Figure: the degraded lead over 60 s; the shaded segments are where the degradations were injected (red:
% noise, darker as the SNR falls; orange: the baseline jump; grey: the lead off). What to look for: at 30 dB
% the noise is hardly visible, at 0 dB the beats are buried.

%% The checks as time series
% Each check is computed on the degraded lead with the settings of the 12-lead checks above, and drawn under
% the signal on the same time axis, with its threshold (dashed): the largest |baseline slope| allowed,
% 1000 uV/s (Philips' 10 mm/s at 10 mm/mV); at most 16 strokes per second (the Philips muscle-artifact
% criterion); a 300-ms window is flat when its range is at most 10 uV. The beat SNR needs several beats: it
% is measured in sliding 4-s windows (about four beats) stepped by 1 s, at the R-peaks of the clean lead
% (peak_det_likelihood), and drawn at the window centres; its dashed line at 10 dB (beat power ten times the
% beat-to-beat residual power) is a reading aid, not a standard. The strokes are drawn on a log scale (a
% count of 0 drawn at 1), and the beat SNR down to -10 dB.
slope_th = 1000.0; stroke_th = 16; snr_th = 10.0; % thresholds: uV/s, strokes per s, dB
win_snr = 4.0; step_snr = 1.0;                    % beat SNR windows: length, step (s)
[slope2, slope_starts] = sqi_baseline_slope(y2, fs2, 'window_s', 1.0, 'median_ms', [200, 600]);
[flat2, flat_starts] = sqi_flat_segments(y2, fs2, 'window_ms', 300, 'flat_range', 10.0);
[strokes2, stroke_starts] = sqi_stroke_count(y2, fs2, 'min_stroke', 100.0, 'window_s', 1.0);
slope2 = abs(slope2);
[~, ~, r2] = peak_det_likelihood(clean, fs2); % R-peaks of the clean lead (1-based)
r2 = r2(:)';
snr_starts = 0.0 : step_snr : t2(end) - win_snr + step_snr/2; % window starts (s)
snr_win = zeros(1, numel(snr_starts));
for k = 1 : numel(snr_starts)
    i0 = round(snr_starts(k)*fs2); i1 = round((snr_starts(k) + win_snr)*fs2);
    snr_win(k) = sqi_beat_snr(y2(i0 + 1 : i1), r2(r2 > i0 & r2 <= i1) - i0, fs2, 'pre_ms', 250, 'post_ms', 450);
end
fprintf('%d R-peaks on the clean lead\n', numel(r2));
fprintf(['windows over the thresholds: |baseline slope| %d of %d (1 s); strokes %d of %d (1 s); flat %d of ' ...
    '%d (300 ms); beat SNR below %g dB %d of %d (4 s)\n'], sum(slope2 > slope_th), numel(slope2), ...
    sum(strokes2 > stroke_th), numel(strokes2), sum(flat2), numel(flat2), snr_th, sum(snr_win < snr_th), ...
    numel(snr_win));

snr_floor = -10.0; % the beat SNR is drawn down to -10 dB: lower values are drawn at it
rows = {{'|baseline slope| (uV/s)', (slope_starts - 1)/fs2, slope2, slope_th}, ...
    {'strokes per s (log scale)', (stroke_starts - 1)/fs2, max(strokes2, 1.0), stroke_th}, ...
    {'flat 300-ms windows', (flat_starts - 1)/fs2, double(flat2), []}, ...
    {'beat SNR (dB), 4-s windows', snr_starts + win_snr/2 - step_snr/2, max(snr_win, snr_floor), snr_th}};
figure('Position', [50 50 1400 1400]);
tl = tiledlayout(5, 1, 'TileSpacing', 'compact');
nexttile
plot(t2, y2, 'k', 'LineWidth', 0.5);
xlim([0 t2(end)]);
shade(gca, segments, true);
ylabel('lead II (uV)');
set(gca, 'XTickLabel', []);
title(tl, 'The checks follow the injected degradations (shaded) and recover after them');
for k = 1 : 4
    nexttile
    row = rows{k};
    stairs([row{2} t2(end)], [row{3} row{3}(end)], 'Color', [0.122 0.467 0.706], 'LineWidth', 1.2);
    hold on
    if k == 2, set(gca, 'YScale', 'log'); end
    if k == 3, set(gca, 'YTick', [0 1], 'YTickLabel', {'no', 'flat'}); ylim([-0.1 1.1]); end
    xlim([0 t2(end)]);
    shade(gca, segments, false);
    if ~isempty(row{4})
        h = plot([0 t2(end)], row{4}*[1 1], '--', 'Color', [0.839 0.153 0.157], 'LineWidth', 1.0);
        legend(h, sprintf('threshold %g', row{4}), 'Location', 'northeastoutside', 'FontSize', 8);
    end
    ylabel(row{1}, 'FontSize', 9);
    if k < 4, set(gca, 'XTickLabel', []); end
end
xlabel('time (s)');
% Figure: the degraded lead (top) and the four checks under it, on the same time axis. What to look for:
% the strokes stay near the clean count at 30 dB, cross their threshold from 20 dB on and drop back at 32 s;
% the baseline slope crosses its threshold in the first second after the jump and decays with the baseline;
% the flat windows mark exactly the lead off (47 to 51 s); the beat SNR falls step by step with the noise,
% dips at the jump and over the lead off (where the windows hold flat beats, it falls far below -10 dB or has
% no value), and recovers on the clean stretches; being measured over 4 s, it starts to fall up to 2 s before
% a degradation and recovers up to 2 s after it. Each check sees its own problem and mostly ignores the
% others.

%% Checks against the injected SNR
% Over the noise steps and the clean stretches (windows wholly inside one of them, away from the jump and the
% lead off), each window's stroke count and beat SNR are drawn against the SNR that was injected there, with
% the median per level (line): the relation is monotonic, so these checks measure the noise level.
levels = [inf, noise_steps(:, 3)']; % inf: clean (no noise)
x_pos = [40.0, noise_steps(:, 3)']; % where the levels are drawn (dB axis): the clean windows at 40
bad_parts = [jump_at jump_end; off2_start off2_end];
panels = {{'strokes per s (1-s windows)', (stroke_starts - 1)/fs2, 1.0, strokes2}, ...
    {'beat SNR (dB, 4-s windows)', snr_starts, win_snr, snr_win}};
panel_titles = {'Strokes rise as the injected SNR falls (log scale)', 'The beat SNR follows the injected SNR'};
figure('Position', [50 50 1400 500]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
for p = 1 : 2
    nexttile
    hold on
    pan = panels{p};
    per_level = cell(1, numel(levels));
    for k = 1 : numel(pan{2})
        lv = level_of(pan{2}(k), pan{2}(k) + pan{3}, bad_parts, snr_true, fs2);
        if ~isempty(lv)
            j = find(levels == lv);
            per_level{j}(end + 1) = pan{4}(k);
        end
    end
    for j = 1 : numel(levels)
        plot(x_pos(j)*ones(1, numel(per_level{j})), per_level{j}, 'o', 'Color', [0.122 0.467 0.706], ...
            'MarkerFaceColor', [0.122 0.467 0.706], 'MarkerSize', 5);
    end
    med = cellfun(@median, per_level);
    h = plot(x_pos, med, '-', 'Color', [0.839 0.153 0.157], 'LineWidth', 1.5);
    fprintf('%s: median per level (clean, 30, 20, 10, 0 dB): %s; windows per level: %s\n', pan{1}, ...
        strtrim(sprintf('%.1f ', med)), strtrim(sprintf('%d ', cellfun(@numel, per_level))));
    [xs, order] = sort(x_pos);
    tick_labels = [{'clean'}, arrayfun(@(v) sprintf('%g', v), levels(2 : end), 'UniformOutput', false)];
    set(gca, 'XTick', xs, 'XTickLabel', tick_labels(order), 'XDir', 'reverse'); % quality worsens to the right
    xlim([-4 44]);
    if p == 1
        set(gca, 'YScale', 'log');
        legend(h, 'median per level', 'Location', 'southeast', 'FontSize', 8);
    else
        legend(h, 'median per level', 'Location', 'northeast', 'FontSize', 8);
    end
    box on
    xlabel('injected SNR (dB)');
    ylabel(pan{1});
    title(panel_titles{p}, 'FontWeight', 'normal');
end
% Figure: each dot is one window inside a noise step or a clean stretch; the line joins the medians. What to
% look for: both checks change monotonically with the injected SNR. The strokes stay at the few of the P, QRS
% and T waves at 30 dB, where the noise (rms about 10 uV) is far below the 100-uV stroke height, then rise by
% a factor of ten per 10-dB step down to 10 dB and saturate at 0 dB; the beat SNR follows the injected SNR
% nearly dB for dB below 30 dB, so it grades the noise level more evenly.

function shade(ax, segments, label)
% Shade the degraded segments on an axis (behind the curves, over the current y-limits); label them at the
% top when asked.
yl = ylim(ax);
hold(ax, 'on');
for k = 1 : numel(segments)
    s = segments(k);
    h = patch(ax, [s.s0 s.s1 s.s1 s.s0], yl([1 1 2 2]), s.color, 'FaceAlpha', s.alpha, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    uistack(h, 'bottom');
    if label
        text(ax, (s.s0 + s.s1)/2, yl(2), s.name, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 8);
    end
end
ylim(ax, yl);
end

function lv = level_of(s0, s1, bad_parts, snr_true, fs)
% The injected SNR of the window [s0, s1) (s) if it lies wholly in one level and away from the jump and the
% lead off; empty otherwise.
lv = [];
if any(s0 < bad_parts(:, 2) & s1 > bad_parts(:, 1))
    return
end
v = unique(snr_true(round(s0*fs) + 1 : round(s1*fs)));
if numel(v) == 1
    lv = v;
end
end
