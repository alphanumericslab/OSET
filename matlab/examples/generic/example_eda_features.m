% example_eda_features - Rising and falling segments of an electrodermal activity
%   (EDA) signal.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_eda_features.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Rising and falling segments of an electrodermal activity (EDA) signal
% The skin conductance rises within a few seconds after a stimulus (a skin conductance response) and recovers
% slowly. eda_features smooths the EDA, divides it at its local maxima and minima, and describes every rising
% segment (trough to peak) and every falling segment (peak to trough) by its level change, its duration and its
% mean and median level; the features are returned per segment and as time series of the length of the signal.
%
% OSET has no EDA recording, so the signal here is synthetic, with responses of known onset, amplitude and rise
% time: at each response the conductance rises by a known amount in a known time and then decays
% exponentially toward the resting level until the next response.
%
% What to look for: every response is found as one rising segment that starts near its true onset; the measured
% amplitudes agree with the true ones within a few percent, and the rise times are a few tenths of a second
% longer than the true ones, since the turning points of a noisy signal are not sharply defined. Try more noise
% (the turning points move further), or two responses closer than the search window 1/f_peaks.
%
% Reference: W. Boucsein, Electrodermal Activity, 2nd ed., Springer, 2012, doi:10.1007/978-1-4614-1126-0.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% A synthetic EDA with known responses
% 120 s at 50 Hz, in microsiemens (uS). The resting level is 4 uS and the record starts 0.6 uS above it, in the
% recovery of an earlier response. Six responses start at known times; each rises by its amplitude (`amp_true`,
% uS) in its rise time (`rise_true`, s), as a quarter of a sine (steep at the onset, flat at the peak), and the
% level then decays exponentially (time constant 8 s) toward the resting level until the next response. Uniform
% white noise of standard deviation 0.01 uS (rand after rng(0): the same numbers in MATLAB and Python) is added.
fs = 50.0; % Hz
t = (0 : floor(120 * fs) - 1) / fs; % s
rest = 4.0; % uS
tau = 8.0; % s, time constant of the recovery
onset_true = [10.0 28.0 45.0 62.0 85.0 100.0]; % s
amp_true = [0.5 1.0 0.3 0.8 0.6 0.4]; % uS
rise_true = [2.0 3.0 1.5 2.5 2.0 1.5]; % s
eda_clean = rest * ones(1, numel(t));
level_0 = rest + 0.6; % uS, level at the first sample
before = t < onset_true(1);
eda_clean(before) = rest + (level_0 - rest) * exp(-t(before) / tau);
level = rest + (level_0 - rest) * exp(-onset_true(1) / tau); % level at the onset of the current response
for k = 1 : numel(onset_true)
    t_peak = onset_true(k) + rise_true(k);
    if k < numel(onset_true), t_next = onset_true(k + 1); else, t_next = inf; end
    rising = t >= onset_true(k) & t < t_peak;
    eda_clean(rising) = level + amp_true(k) * sin(0.5 * pi * (t(rising) - onset_true(k)) / rise_true(k));
    falling = t >= t_peak & t < t_next;
    eda_clean(falling) = rest + (level + amp_true(k) - rest) * exp(-(t(falling) - t_peak) / tau);
    level = rest + (level + amp_true(k) - rest) * exp(-(t_next - t_peak) / tau); % where the next response starts
end
noise_sd = 0.01; % uS
rng(0);
eda = eda_clean + noise_sd * sqrt(12) * (rand(1, numel(t)) - 0.5); % uS

%% Rising and falling segments
% The smoothing cutoff is 1 Hz (a response lasts seconds, so only the noise is removed) and the search window is
% 5 s (`f_peaks` = 0.2 Hz: responses at least 5 s apart). The segments are returned as sample indexes (0-based in
% Python, 1-based in MATLAB).
%
% What to look for in the figure: the smoothed EDA (black) on the noisy one (gray); each rising segment (red) runs
% from a trough (blue mark) to the next peak (red mark) and starts near the true onset of a response (dotted line).
f_smooth = 1.0; % Hz
f_peaks = 0.2; % Hz
feat = eda_features(eda, fs, f_smooth, f_peaks);
eda_lp = feat.eda_lp;
rise = feat.rise_segments;
fall = feat.fall_segments;
fprintf('%d rising and %d falling segments; %d true responses\n', numel(rise.onset), numel(fall.onset), ...
    numel(onset_true));

figure('Position', [50 50 1400 500]);
h = plot(t, eda, 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8); hold on;
h(2) = plot(t, eda_lp, 'k', 'LineWidth', 1);
for k = 1 : numel(rise.onset)
    seg = rise.onset(k) : rise.offset(k);
    h(3) = plot(t(seg), eda_lp(seg), 'Color', line_colors(4, :), 'LineWidth', 3);
end
h(4) = plot(t(feat.peak_indexes), eda_lp(feat.peak_indexes), 'rv', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
h(5) = plot(t(feat.nadir_indexes), eda_lp(feat.nadir_indexes), 'b^', 'MarkerSize', 7, 'MarkerFaceColor', 'b');
for o = onset_true
    h(6) = xline(o, 'k:', 'LineWidth', 0.8);
end
xlim([0 t(end)]);
xlabel('time (s)'); ylabel('skin conductance (uS)');
title('Each response is one rising segment, from a minimum to the next maximum');
legend(h, {'EDA', 'smoothed EDA (eda\_lp)', 'rising segments', 'maxima', 'minima', 'true onsets'}, ...
    'Location', 'northeastoutside', 'FontSize', 8);
grid on;

%% The measured responses against the truth
% Each response is matched with the rising segment that starts nearest to its true onset (within 1 s). The
% level changes slowly just before an onset and around a peak, so the noise moves the minimum and the maximum by
% a few tenths of a second along a nearly flat stretch: the amplitude is hardly changed, but the measured rise is
% longer than the true one.
%
% What to look for in the figure: the measured amplitudes (left) lie on the line of identity; the measured rise
% times (right) are 0.2 to 0.6 s above it.
t_onset = (rise.onset - 1) / fs; % s (1-based sample indexes)
matched = zeros(1, numel(onset_true)); % the segment of each response
for k = 1 : numel(onset_true)
    [~, matched(k)] = min(abs(t_onset - onset_true(k)));
end
found = abs(t_onset(matched) - onset_true) < 1.0; % within 1 s of the true onset
amp_est = rise.amp(matched(found)); % uS
rise_est = rise.width(matched(found)); % s
fprintf('response  onset (s)  amplitude true/measured (uS)  rise time true/measured (s)\n');
k_found = find(found);
for j = 1 : numel(k_found)
    k = k_found(j);
    fprintf('%8d %10.1f %15.2f / %.2f %18.2f / %.2f\n', k, onset_true(k), amp_true(k), amp_est(j), rise_true(k), ...
        rise_est(j));
end
fprintf('responses without a rising segment: [%s]\n', num2str(find(~found)));

figure('Position', [50 50 1100 450]);
truths = {amp_true(found), rise_true(found)}; ests = {amp_est, rise_est};
names = {'amplitude', 'rise time'}; units = {'uS', 's'};
for p = 1 : 2
    subplot(1, 2, p);
    lim = [0, 1.2 * max([truths{p}, ests{p}])];
    plot(lim, lim, 'k--', 'LineWidth', 1); hold on;
    plot(truths{p}, ests{p}, 'o', 'Color', line_colors(4, :), 'MarkerFaceColor', line_colors(4, :), 'MarkerSize', 8);
    xlim(lim); ylim(lim);
    xlabel(sprintf('true %s (%s)', names{p}, units{p})); ylabel(sprintf('measured %s (%s)', names{p}, units{p}));
    title(sprintf('Response %s: measured against true', names{p}));
    legend({'identity', 'responses'}, 'Location', 'northwest', 'FontSize', 8);
    grid on;
end

%% The features as time series
% Each feature is also returned as a signal of the length of the EDA, for use with other signals on the same time
% base: the value of a segment is held over its samples, interpolated between the segments and smoothed.
%
% What to look for in the figure: the series `rise_amp` (line) passes through the amplitude of every rising segment
% (marks, drawn at the middle of the segment) and moves gradually from one response to the next.
t_mid = (0.5 * (rise.onset + rise.offset) - 1) / fs; % s
figure('Position', [50 50 1400 400]);
plot(t, feat.rise_amp, 'Color', line_colors(4, :), 'LineWidth', 1.5); hold on;
plot(t_mid, rise.amp, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
xlim([0 t(end)]);
xlabel('time (s)'); ylabel('rise amplitude (uS)');
title('The rise amplitude as a time series: held over each segment, interpolated in between');
legend({'rise\_amp (time series)', 'amplitude of each rising segment'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on;
