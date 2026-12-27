% example_heart_rate_variability - Heart rate variability: the HRV measures of an ECG and what each means.
%
%   The R-peaks of 20 minutes of ECG (peak_det_likelihood_long_recs), the
%   rejection of the wrong RR intervals, and the measures of hrv (alias
%   heart_rate_variability): time domain, Poincare plot, spectral powers,
%   sliding windows, detrended fluctuation analysis and entropy, and heart
%   rate turbulence; with synthetic series of known answer.
%
%   References: Task Force of the European Society of Cardiology and the
%   North American Society of Pacing and Electrophysiology, "Heart rate
%   variability: standards of measurement, physiological interpretation and
%   clinical use," Circulation, 93(5):1043-1065, 1996,
%   doi:10.1161/01.CIR.93.5.1043.
%   F. Shaffer and J. P. Ginsberg, "An overview of heart rate variability
%   metrics and norms," Front. Public Health, 5:258, 2017,
%   doi:10.3389/fpubh.2017.00258.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_heart_rate_variability.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Heart rate variability: from the R-peaks to the HRV measures, and what each of them means
% The intervals between the heartbeats are never equal. Heart rate variability (HRV) measures how much, how fast
% and with which pattern they change. `hrv` (and its alias `heart_rate_variability`) computes the usual measures
% from the beat times:
%
% * time domain (ms): SDNN (overall variability), RMSSD and pNN50 (beat-to-beat variability), SDANN and SDNN index
%   (between and within segments of 5 minutes);
% * Poincaré plot (ms): SD1 (across the identity line, beat-to-beat) and SD2 (along it, slower changes);
% * spectrum (ms²): the powers of the ULF, VLF, LF (0.04 to 0.15 Hz) and HF (0.15 to 0.4 Hz, where the respiration
%   is) bands;
% * dynamics: acceleration and deceleration capacities (ms), approximate, sample and multiscale entropies, and the
%   exponents of the detrended fluctuation analysis (DFA);
% * heart rate turbulence: the response of the heart rate to a premature ventricular beat.
%
% The example goes through them with 20 minutes of a real ECG and, where a known answer helps, with a synthetic
% series. What to look for: 6 wrong intervals out of 1622 increase RMSSD by half, so the detection errors must be
% rejected first; the powers are those of the oscillations put in the series; and two series with the same SDNN can
% have very different dynamics. Try another record, or other limits for the rejection of the intervals.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% From the ECG to the RR intervals
% The first 20 minutes of ecg_0013 (the maternal ECG channel of a recording during pregnancy, 1600 Hz, amplitude
% units not documented), with the baseline wander removed by a zero-phase low-pass filter (cut-off 0.5 Hz). The
% R-peaks are detected by `peak_det_likelihood_long_recs` in 10-s segments, each padded with 1 s of the
% neighboring samples. An RR interval is the time between two successive R-peaks.
%
% The figure shows 8 s of the ECG with the detected R-peaks and the RR intervals (s). What to look for: one R-peak
% has no mark. The detector missed it, and the two intervals around it became a single one of about twice the
% usual length.
rec = load('ecg_0013.mat');
fs = rec.fs; % Hz
duration = 1200.0; % s
x = rec.data(1, 1 : round(duration * fs));
x = x - lp_filter_zero_phase(x, 0.5 / fs);
t = (0 : length(x) - 1) / fs; % s
seg_len = 10.0; pad_len = 1.0; % s: detection segments and their padding
[~, ~, r_peaks] = peak_det_likelihood_long_recs(x, fs, seg_len, pad_len);
r_peaks = r_peaks(:)';
beat_times = (r_peaks - 1) / fs; % s, from the first sample (as in Python)
rr = diff(beat_times); % s
[~, k_missed] = max(rr); % the longest RR interval
fprintf('%d R-peaks, RR from %.3f to %.3f s, median %.3f s\n', length(r_peaks), min(rr), max(rr), median(rr));
fprintf('the longest RR interval starts at %.2f s\n', beat_times(k_missed));

half_view = 4.0; % s
center = (beat_times(k_missed) + beat_times(k_missed + 1)) / 2; % s
in_view = abs(t - center) <= half_view;
figure('Position', [100 100 1400 350]);
colororder(gcf, line_colors);
plot(t(in_view), x(in_view), 'k', 'LineWidth', 0.8); hold on
shown = find(abs(beat_times - center) <= half_view);
plot(beat_times(shown), x(r_peaks(shown)), 'ro', 'MarkerSize', 8);
y_lab = 1.1 * max(x(in_view));
for k = shown(1 : end - 1)
    color = 'k';
    if k == k_missed, color = 'r'; end
    text((beat_times(k) + beat_times(k + 1)) / 2, y_lab, sprintf('%.2f s', rr(k)), ...
        'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', color);
end
xlim([center - half_view, center + half_view]); ylim([1.1 * min(x(in_view)), 1.3 * max(x(in_view))]);
xlabel('time (s)'); ylabel('ECG (units not documented)');
title('A missed R-peak merges two RR intervals into one of twice the usual length (in red)');
legend('ECG', 'detected R-peaks', 'Location', 'northeastoutside', 'FontSize', 9);
grid on

%% Which intervals to analyze
% HRV is defined on the normal-to-normal (NN) intervals: those between two sinus beats, both correctly detected.
% `hrv` excludes the intervals outside the bounds `nn_min` and `nn_max` (0.3 and 1.8 s by default), but the
% interval of the missed beat is within them. When there are no beat annotations, the wrong intervals must be found
% otherwise. Here an interval is accepted when it differs by at most 20 % from the median of the 11 intervals
% around it; the result is given to `hrv` as `interval_mask`, one flag per interval. (When the beat types are
% known, give the flags `is_sinus` and `is_pvc` instead, one per beat.)
%
% The figure shows the RR intervals over the 20 minutes. What to look for: the rejected intervals (red circles)
% stand out from the series, the slow trends and the fast fluctuations of the others are kept.
half_window = 5; % intervals on each side
max_change = 0.2; % fraction of the local median
local_median = zeros(size(rr));
for k = 1 : length(rr)
    local_median(k) = median(rr(max(1, k - half_window) : min(length(rr), k + half_window)));
end
accepted = abs(rr ./ local_median - 1) <= max_change;
fprintf('%d of %d RR intervals rejected\n', sum(~accepted), length(rr));

rr_times = beat_times(2 : end); % s: the end of each interval
figure('Position', [100 100 1400 400]);
colororder(gcf, line_colors);
plot(rr_times / 60, 1000 * rr, 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6); hold on
plot(rr_times(~accepted) / 60, 1000 * rr(~accepted), 'ro', 'MarkerSize', 8);
xlim([0, duration / 60]);
xlabel('time (min)'); ylabel('RR interval (ms)');
title('The wrong intervals differ by more than 20 % from the intervals around them');
legend('RR intervals', 'rejected', 'Location', 'northeastoutside', 'FontSize', 9);
grid on

%% Time domain: the effect of a few wrong intervals
% `hrv` returns the measures of the record (`metrics`) and the intermediate results (`info`). It takes the beat
% times in s; `time_step`, the sampling period of the ECG, is their resolution. A rejected interval interrupts the
% series: no difference is taken across it, and nothing is interpolated.
%
% The table compares the measures with and without the wrong intervals. What to look for: the mean interval (AVNN)
% hardly changes and SDNN is 11 % larger with the wrong intervals, but RMSSD, which is computed from the squared
% differences between neighbors, is 51 % larger (39 instead of 26 ms).
all_rr = hrv(beat_times, [], [], [], 1 / fs);
[metrics, info] = hrv(beat_times, [], [], [], 1 / fs, [], struct('interval_mask', accepted));
fprintf('measure            all RR   accepted\n');
rows = {'avnn', 'AVNN (ms)'; 'sdnn', 'SDNN (ms)'; 'rmssd', 'RMSSD (ms)'; 'pnn50', 'pNN50 (%)'; ...
    'sdann', 'SDANN (ms)'; 'sdnni', 'SDNN index (ms)'; 'hr_mean', 'mean HR (bpm)'};
for k = 1 : size(rows, 1)
    fprintf('%-16s %8.1f   %8.1f\n', rows{k, 2}, all_rr.(rows{k, 1}), metrics.(rows{k, 1}));
end
alias = heart_rate_variability(beat_times, [], [], [], 1 / fs, [], struct('interval_mask', accepted));
fprintf('heart_rate_variability gives the same RMSSD: %s\n', mat2str(alias.rmssd == metrics.rmssd));

%% Poincaré plot
% Each point is an NN interval against the one before it. On the identity line the interval does not change from
% one beat to the next. SD1 is the dispersion across this line (the beat-to-beat variability, SD1 = SDSD / √2,
% SDSD being the standard deviation of the differences) and SD2 the dispersion along it (the slower changes). The
% ellipse has SD1 and SD2 as half-axes.
%
% What to look for: (left) the pairs with a wrong interval are far from the line and widen the ellipse; (right)
% without them the cloud is elongated along the line, as in a normal sinus rhythm: most of the variability is slow.
angle_ = linspace(0, 2 * pi, 200);
figure('Position', [100 100 1200 580]);
colororder(gcf, line_colors);
names = {'all RR intervals', 'accepted intervals'};
measures = {all_rr, metrics};
flags = {true(size(rr)), accepted};
for j = 1 : 2
    m = measures{j};
    pair = flags{j}(1 : end - 1) & flags{j}(2 : end);
    u = 1000 * rr(1 : end - 1); u = u(pair); % ms
    v = 1000 * rr(2 : end); v = v(pair); % ms
    subplot(1, 2, j);
    plot(u, v, '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 6); hold on
    plot([400 1600], [400 1600], 'k:', 'LineWidth', 1);
    along = m.sd2 * cos(angle_); across = m.sd1 * sin(angle_);
    plot(mean(u) + (along - across) / sqrt(2), mean(v) + (along + across) / sqrt(2), 'r', 'LineWidth', 2);
    axis square; xlim([400 1600]); ylim([400 1600]);
    xlabel('NN interval i (ms)'); ylabel('NN interval i + 1 (ms)');
    title(sprintf('%s: SD1 %.0f ms, SD2 %.0f ms', names{j}, m.sd1, m.sd2));
    grid on
    if j == 1
        legend('pairs of intervals', 'identity line', 'ellipse of SD1 and SD2', 'Location', 'northeast', 'FontSize', 9);
    end
end
sgtitle('A few wrong intervals inflate the beat-to-beat variability (SD1)');

%% Spectral powers: a series with a known answer
% An oscillation of the NN intervals of amplitude A (ms) has the power A²/2 (ms²), found in the band of its
% frequency. A synthetic series of 10 minutes at 75 bpm has two of them: 20 ms at 0.1 Hz, in the LF band (200 ms²),
% and 10 ms at 0.25 Hz (15 breaths per minute), in the HF band (50 ms²).
%
% The table gives the powers of the four estimators. The default, 'lomb', uses the NN intervals at the times of the
% beats and finds the two powers. The others first interpolate the series on a uniform grid, and the linear
% interpolation attenuates the fast oscillations: they find about a quarter less HF power. So powers should only
% be compared when they come from the same estimator. The figure shows the density of the default estimator: one
% peak per oscillation, and the power of a band is the area under the curve.
%
% `hrv` reports the power of a band only when the record lasts at least 10 periods of the lower edge of the band,
% the recommendation of the Task Force (1996): 67 s for HF (0.15 Hz), 250 s for LF (0.04 Hz) and about 50 minutes
% for VLF (0.0033 Hz) and ULF. The 10 minutes of this series are enough for LF and HF. For 'welch' the rule applies
% to the blocks that it averages: the default blocks of 300 s (`welch_seconds`), the 5-minute segment of the Task
% Force, are long enough for LF; with blocks of 120 s only HF would be reported.
a_lf = 20.0; a_hf = 10.0; % ms: amplitudes of the oscillations
f_lf = 0.1; f_hf = 0.25; % Hz
nn_mean = 0.8; % s
beats = zeros(1, 751); % s
for k = 1 : 750
    mid = beats(k) + nn_mean / 2; % s: middle of the interval
    beats(k + 1) = beats(k) + nn_mean + (a_lf * sin(2 * pi * f_lf * mid) + a_hf * sin(2 * pi * f_hf * mid)) / 1000;
end
fprintf('expected: LF %.0f, HF %.0f ms^2\n', a_lf^2 / 2, a_hf^2 / 2);
for method = {'fft', 'welch', 'burg', 'lomb'}
    % the peaks of an exact oscillation are very narrow for 'burg': a finer frequency grid shows them
    [m_syn, i_syn] = hrv(beats, struct('method', method{1}, 'fft_padding', 64));
    fprintf('%-5s: LF %5.1f, HF %4.1f ms^2, LF/HF %.2f\n', method{1}, m_syn.lf, m_syn.hf, m_syn.lf_hf);
end

figure('Position', [100 100 1200 380]);
plot_bands(m_syn, i_syn, 3);
xlabel('frequency (Hz)');
title('Two oscillations of the NN intervals: the area of each band is the power A^2/2 of its oscillation');

%% Spectrum of the recorded NN intervals
% The standard short-term analysis uses 5 minutes, which contain 12 periods of the slowest LF oscillation (0.04 Hz):
% more than the 10 periods that the Task Force (1996) asks for. Two segments of the record are compared: minutes 5 to
% 10 and minutes 12 to 17. A 5-minute segment is too short for the VLF and ULF bands (below 0.04 Hz), which would
% need about 50 minutes: `hrv` returns them as NaN, and the figure starts at 0.04 Hz. The total power is still that
% of all the frequencies below 0.4 Hz, so it is larger than LF + HF.
%
% What to look for: unlike the synthetic one, a recorded spectrum is spread over each band. From the first segment to
% the second the LF power increases by about half and the HF power hardly changes (+6 %), so the ratio LF/HF
% increases. The ratio alone does not say which of the two powers changed: report the powers too.
segments = [300 600; 720 1020]; % s
lf_hf = zeros(1, size(segments, 1));
figure('Position', [100 100 1200 650]);
for j = 1 : size(segments, 1)
    inside = find(beat_times >= segments(j, 1) & beat_times < segments(j, 2));
    [m, i] = hrv(beat_times(inside), [], [], [], 1 / fs, [], struct('interval_mask', accepted(inside(1 : end - 1))));
    lf_hf(j) = m.lf_hf;
    fprintf(['minutes %.0f to %.0f: LF %.0f, HF %.0f ms^2, LF/HF %.2f, LF %.0f and HF %.0f normalized units, ' ...
        'total %.0f ms^2, VLF %g, ULF %g\n'], segments(j, :) / 60, m.lf, m.hf, m.lf_hf, m.lf_nu, m.hf_nu, ...
        m.total_power, m.vlf, m.ulf);
    subplot(2, 1, j);
    plot_bands(m, i, 3);
    ylim([0 32000]); % ms^2/Hz: the same scale for both segments
    title(sprintf('minutes %.0f to %.0f: LF/HF %.2f', segments(j, :) / 60, m.lf_hf));
end
xlabel('frequency (Hz)');
sgtitle('The LF power increases from one segment to the other, the HF power hardly changes');

%% How the measures change with time
% With `window` (s) and `increment` (s), `hrv` also computes the measures in sliding windows, here of 5 minutes
% every 30 s: `info.windows` has the metrics of each window, `info.window_start` their start and
% `info.window_coverage` the fraction of each window covered by accepted intervals (a window with less than
% 80 % is left out). The beats are given here as sample indexes, with the sampling frequency of the ECG.
%
% What to look for: RMSSD goes from 22 to 30 ms and back to 24 ms within the 20 minutes, a change of more than a third,
% while the heart rate stays between 79 and 84 bpm. The two curves do not follow each other. One value for the whole
% record hides this, so measures of different durations or moments are not interchangeable.
params = struct('time_unit', 'samples', 'fs', fs, 'interval_mask', accepted, 'window', 300, 'increment', 30);
[~, win] = hrv(r_peaks, params);
centers = (win.window_start + 150) / 60; % min
win_hr = cellfun(@(w) w.hr_from_avnn, win.windows); % bpm
win_rmssd = cellfun(@(w) w.rmssd, win.windows); % ms
fprintf('%d windows, coverage %.1f to %.1f %%\n', length(centers), 100 * min(win.window_coverage), ...
    100 * max(win.window_coverage));
c = corrcoef(win_hr, win_rmssd);
fprintf('heart rate %.1f to %.1f bpm, RMSSD %.1f to %.1f ms, correlation %.2f\n', min(win_hr), max(win_hr), ...
    min(win_rmssd), max(win_rmssd), c(1, 2));
figure('Position', [100 100 1200 500]);
colororder(gcf, line_colors);
subplot(2, 1, 1);
plot(centers, win_hr, 'o-', 'MarkerSize', 4);
ylabel('heart rate (bpm)'); grid on
subplot(2, 1, 2);
plot(centers, win_rmssd, 'o-', 'MarkerSize', 4, 'Color', line_colors(2, :));
ylabel('RMSSD (ms)'); xlabel('center of the 5-minute window (min)'); grid on
sgtitle('RMSSD changes by more than a third within 20 minutes, the heart rate by a few bpm');

%% Beyond the amount of variability: its order
% SDNN does not depend on the order of the intervals. Two measures that do are the detrended fluctuation analysis and
% the sample entropy. The DFA exponents are the slopes of the fluctuation against the box size, on logarithmic
% axes: 0.5 for intervals without memory, 1 for the long-range correlations of a healthy heart rate, 1.5 for a
% random walk. The sample entropy is large when a pattern of intervals does not help to predict the next one.
%
% The accepted intervals of the record are compared with the same intervals in a shuffled order (that of a sequence of
% pseudo-random numbers, written out here so that both languages use the same one). What to look for: SDNN is the
% same, but the slopes of the shuffled series are close to 0.5 (no memory) and its sample entropy is larger.
nn = rr(accepted); % s
keys = ones(1, length(nn));
for k = 2 : length(nn)
    keys(k) = mod(16807 * keys(k - 1), 2^31 - 1); % Lehmer's pseudo-random numbers
end
[~, order] = sort(keys);
names = {'recorded order', 'shuffled order'};
series = {nn, nn(order)};
markers = {'o-', 's-'};
nonlinear = zeros(2, 4);
figure('Position', [100 100 900 500]);
colororder(gcf, line_colors);
labels = cell(1, 2);
for j = 1 : 2
    [m, i] = hrv([0, cumsum(series{j})], struct('method', 'none'));
    nonlinear(j, :) = [m.sdnn, m.alpha1, m.alpha2, m.sampen];
    fprintf('%-15s: SDNN %.1f ms, alpha1 %.2f, alpha2 %.2f, sample entropy %.2f\n', names{j}, nonlinear(j, :));
    loglog(i.dfa_sizes, i.dfa_fluctuation, markers{j}, 'MarkerSize', 4); hold on
    labels{j} = sprintf('%s: \\alpha1 = %.2f, \\alpha2 = %.2f', names{j}, m.alpha1, m.alpha2);
end
xline(16, 'k:', 'LineWidth', 1);
xlabel('box size (NN intervals)'); ylabel('fluctuation (ms)');
title('The same intervals, shuffled: the same SDNN, but no memory left (slope about 0.5)');
legend(labels{:}, 'limit between \alpha1 and \alpha2 (16 intervals)', 'Location', 'northwest', 'FontSize', 9);
grid on

%% Heart rate turbulence
% After a premature ventricular complex (PVC) and its compensatory pause, a healthy heart rate first accelerates,
% then decelerates. The turbulence onset (TO, %) is the relative change from the two intervals before the PVC to the
% two after the pause: negative for an acceleration. The turbulence slope (TS, ms per NN interval) is the steepest
% rise over five intervals. They need PVCs flagged by `is_pvc` (at least five by default), with enough sinus beats
% around them; they were defined on 24-hour records.
%
% The record above has no annotated PVC, so the figure uses a synthetic series: six PVCs in a rhythm of 1000 ms, each
% followed by intervals of 930, 940, ... ms. What to look for: the drop after the pause and the line of the steepest
% rise; TO = 100 x (930 + 940 - 2000) / 2000 = -6.5 % and TS = 10 ms per interval, as expected.
after = min(930 + 10 * (0 : 14), 1000); % ms: 930, 940, ..., 1000, 1000, ...
one_pvc = [1000 * ones(1, 5), 700, 1300, after]; % ms: before, coupling, pause, after
n_pvcs = 6;
t_pvc = [0, cumsum(repmat(one_pvc, 1, n_pvcs))] / 1000; % s
is_pvc = false(size(t_pvc));
is_pvc(7 : length(one_pvc) : end) = true; % the beat that ends each coupling interval
[turb, turb_info] = hrv(t_pvc, [], [], [], 0.001, is_pvc);
fprintf('%d of %d PVCs used: TO %.1f %%, TS %.1f ms per interval\n', turb_info.n_hrt, turb_info.n_pvcs, turb.to, turb.ts);
number = -6 : 15; % interval number, 0 for the compensatory pause
figure('Position', [100 100 1200 420]);
plot(number, one_pvc, 'o-', 'Color', [0.5 0.5 0.5], 'MarkerFaceColor', [0.5 0.5 0.5]); hold on
plot([-1 0], one_pvc(6 : 7), 'ks', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
plot(number([4 5]), one_pvc([4 5]), 'bo', 'MarkerSize', 9);
plot(number([8 9]), one_pvc([8 9]), 'ro', 'MarkerSize', 9);
plot([1 5], 930 + turb.ts * [0 4], 'Color', [0.2 0.6 0.2], 'LineWidth', 3);
xlabel('interval number (0: compensatory pause)'); ylabel('interval (ms)');
title(sprintf('After a PVC the heart rate accelerates (TO = %.1f %%), then decelerates (TS)', turb.to));
legend('NN intervals around a PVC', 'coupling interval and pause', 'two intervals before', 'two intervals after', ...
    sprintf('slope TS = %.0f ms per interval', turb.ts), 'Location', 'northeastoutside', 'FontSize', 9);
grid on

%% What to remember
% * Reject the wrong intervals first: RMSSD, pNN50, SD1 and HF are the most sensitive to them.
% * Compare records of the same duration, analyzed with the same estimator and settings (`info.params` has them
%   all), and give the heart rate with the HRV measures.
% * A NaN means that the record does not allow the measure (too few intervals, too short, no PVC).
% * An increase of the beat-to-beat variability is not always a sign of health: it can be an erratic rhythm. The heart
%   rate fragmentation indexes (`hrf`, in example_heart_rate) measure this.

%% Local function
function plot_bands(m, i, first)
% Spectral density of the NN intervals from band number first (1: ULF), the area of each band in color
band_names = {'ULF', 'VLF', 'LF', 'HF'};
band_colors = {[0.85 0.85 0.85], [0.75 0.75 0.75], [1.000 0.498 0.055], [0.122 0.467 0.706]};
f = i.frequency_hz; p = i.psd; edges = i.params.bands;
h = gobjects(1, 0);
labels = {};
for j = first : 4
    sel = f >= edges(j) & f <= edges(j + 1);
    h(end + 1) = area(f(sel), p(sel), 'FaceColor', band_colors{j}, 'FaceAlpha', 0.6, 'EdgeColor', 'none'); %#ok<AGROW>
    hold on
    labels{end + 1} = sprintf('%s: %.0f ms^2', band_names{j}, m.(lower(band_names{j}))); %#ok<AGROW>
end
shown = f >= edges(first);
plot(f(shown), p(shown), 'k', 'LineWidth', 0.8);
xlim([edges(first), edges(end)]); ylim([0, 1.1 * max(p(shown))]);
ylabel('PSD (ms^2/Hz)');
legend(h, labels, 'Location', 'northeast', 'FontSize', 9);
grid on
end
