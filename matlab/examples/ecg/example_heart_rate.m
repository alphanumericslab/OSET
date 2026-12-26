% example_heart_rate - Heart rate, RR interval smoothing, heart rate fragmentation and variability.
%
%   The R-peaks of an ECG (peak_det_likelihood_long_recs), the average
%   heart rate of the segment (hr_calculation, hr_from_peaks), the removal
%   of outliers from a beat-to-beat heart rate series (hr_smoother,
%   hr_smoother_conditional), on a steady and on a changing heart rate,
%   the heart rate fragmentation indexes (hrf, heart_rate_fragmentation)
%   and the heart rate variability (hrv, heart_rate_variability).
%
%   Reference: M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate
%   fragmentation: a new approach to the analysis of cardiac interbeat
%   interval dynamics," Front. Physiol., 8:255, 2017,
%   doi:10.3389/fphys.2017.00255.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_heart_rate.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Heart rate, RR interval smoothing, heart rate fragmentation and variability
% From the R-peaks of an ECG to its heart rate:
%
% * `peak_det_likelihood_long_recs`: the R-peaks, by the likelihood-based detector of OSET run segment by
%   segment (the recommended detector; the segments let its thresholds follow a long record);
% * `hr_calculation`: the average heart rate of a segment, from R-peaks it detects itself (on the ECG or
%   its power envelope), averaged by the mean, median or trimmed mean of the RR intervals;
% * `hr_from_peaks`: the same average from an R-peak impulse train found beforehand;
% * `hr_smoother` and `hr_smoother_conditional`: replace the outliers of a beat-to-beat heart rate series
%   (missed or false R-peaks) by a median; `hr_smoother` compares every beat with one global level (the
%   median of the whole series), `hr_smoother_conditional` with the median of its neighboring beats;
% * `hrf` (and its alias `heart_rate_fragmentation`): the heart rate fragmentation indexes of Costa et
%   al., which measure how often the heart rate changes direction from beat to beat: PIP (percentage of
%   inflection points), IALS (inverse of the average length of the acceleration/deceleration segments),
%   PSS (percentage of short segments) and PAS (percentage of alternating segments);
% * `hrv` (and its alias `heart_rate_variability`): the heart rate variability (HRV) measures, here SDNN and
%   RMSSD, which measure how much the intervals change.
%
% What to look for: the averages agree within about 1 bpm on a clean record; on a steady heart rate both
% smoothers remove the spikes added to the series, but when the heart rate changes (exercise) only the
% conditional smoother leaves the genuine beats alone; the fragmentation indexes rise from a smooth to an
% alternating NN series; and one premature beat multiplies RMSSD by three. Try a larger outlier threshold,
% or the fragmentation of another record.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data and R-peaks
% The first 120 s of lead 1 of ecg_0005 (QT database, 250 Hz, mV), with the baseline wander removed by
% a zero-phase low-pass filter (cut-off 0.5 Hz, below the heart rate). The R-peaks are detected by
% `peak_det_likelihood_long_recs` in 10-s segments, each padded with 1 s of the neighboring samples;
% the consensus peaks (the third output) are the recommended ones.
%
% The figure shows 6 s of the ECG with the detected R-peaks. What to look for: one mark on every R wave,
% including a premature beat that comes 0.40 s after the previous beat (instead of about 0.74 s) and is
% followed by a longer, compensatory pause (1.08 s).
rec = load('ecg_0005.mat');
fs = rec.fs; % Hz
duration = 120.0; % s: about 160 beats
x = rec.data(1, 1 : round(duration * fs)); % mV
x = x - lp_filter_zero_phase(x, 0.5 / fs);
t = (0 : length(x) - 1) / fs; % s
seg_len = 10.0; pad_len = 1.0; % s: detection segments and their padding
[~, ~, r_peaks] = peak_det_likelihood_long_recs(x, fs, seg_len, pad_len);
r_peaks = r_peaks(:)';
rr = diff(r_peaks) / fs; % s
[~, k_pb] = min(rr); k_pb = k_pb + 1; % the premature beat: the end of the shortest RR interval
fprintf('%d R-peaks, RR from %.3f to %.3f s; premature beat at %.2f s\n', length(r_peaks), min(rr), max(rr), ...
    t(r_peaks(k_pb)));

win = [26.0 32.0]; % s: the window shown, around the premature beat
in_win = t >= win(1) & t <= win(2);
figure('Position', [100 100 1400 350]);
colororder(gcf, line_colors);
plot(t, x, 'k', 'LineWidth', 0.8); hold on
plot(t(r_peaks), x(r_peaks), 'ro', 'MarkerSize', 8);
y_lab = 1.08 * max(x(in_win));
for k = find(t(r_peaks(1:end-1)) >= win(1) & t(r_peaks(2:end)) <= win(2))
    text((t(r_peaks(k)) + t(r_peaks(k + 1))) / 2, y_lab, sprintf('%.2f s', rr(k)), ...
        'HorizontalAlignment', 'center', 'FontSize', 9);
end
xlim(win); ylim([min(x(in_win)) - 0.1, 1.25 * max(x(in_win))]);
xlabel('time (s)'); ylabel('ECG (mV)');
title('Every beat is detected, including a premature beat (RR 0.40 s) and its compensatory pause');
legend('ECG (lead 1)', sprintf('R-peaks\n(peak\\_det\\_likelihood\\_long\\_recs)'), 'Location', 'northeastoutside', ...
    'FontSize', 9);
grid on

%%
% The labels are the RR intervals (s) between successive R-peaks.
%
%% Average heart rate of the segment
% `hr_calculation` with an expected heart rate of 1.2 Hz (72 bpm; the local search finds one beat per
% window of about one expected beat period), three R-peak searches and averages; the power envelopes
% are smoothed over 60 samples (240 ms, a little more than a QRS width). `hr_from_peaks` averages the
% RR intervals of a given impulse train: here that of the R-peaks above, by the median and by the mean
% without the 2 shortest and the 2 longest intervals (which drops the premature beat and its pause).
f_hr = 1.2; % Hz: expected heart rate
params = struct('wlen', 60); % samples: power envelope smoothing
methods = {'LOCAL-PEAKS', 'mean'; 'LOCAL-PEAKS-REFINED', 'median'; 'POWER-ENVELOPE', 'median'};
for k = 1 : size(methods, 1)
    [hr, peaks, hr_std] = hr_calculation(x, f_hr, fs, methods{k, 1}, methods{k, 2}, params);
    fprintf('%-20s %-6s: HR %5.1f bpm, RR standard deviation %5.1f ms, %d beats\n', methods{k, 1}, ...
        methods{k, 2}, hr, hr_std / fs * 1000, sum(peaks));
end
train = zeros(1, length(x));
train(r_peaks) = 1; % R-peak impulse train
trim = 2; % intervals removed at each end before the trimmed mean
fprintf('hr_from_peaks: median %.1f bpm, trimmed mean %.1f bpm\n', hr_from_peaks(train, fs, 0, 'median'), ...
    hr_from_peaks(train, fs, trim, 'trmean'));

%% Outliers of a steady beat-to-beat heart rate
% Three beats of the beat-to-beat heart rate (60 / RR, bpm) are replaced by 150, 30 and 140 bpm, as
% missed or false R-peaks would do. Samples that deviate by 25 bpm or more (from the median of the
% series for `hr_smoother`, from the median of the +/-3 neighboring beats for
% `hr_smoother_conditional`) are replaced by the median of the +/-3 neighboring beats.
%
% The figure shows the first 45 beats. What to look for: the three spikes (red circles) are brought back
% to the surrounding rate, and on this steady rhythm the two smoothers give the same output. The
% premature beat (beat 39, 148 bpm) and its compensatory pause (beat 40, 56 bpm) are genuine: the
% premature beat is also replaced by both smoothers (it deviates by more than 60 bpm), the pause is kept
% (less than 25 bpm below the median). Whether a premature beat should be removed depends on the
% analysis (heart rate variability is computed on sinus beats only).
hr_beats = 60 ./ rr; % bpm, one value per RR interval
hr_noisy = hr_beats;
spikes = [6 13 21]; % beats corrupted (1-based; 5, 12 and 20 in Python)
hr_noisy(spikes) = [150 30 140];
excluded = 25; % bpm: deviation of an outlier
half_window = 3; % beats: half-length of the median window
y1 = hr_smoother(hr_noisy, excluded, half_window);
y2 = hr_smoother_conditional(hr_noisy, excluded, half_window);
fprintf('corrupted beats, noisy / hr_smoother / hr_smoother_conditional / original (bpm):\n');
for k = spikes
    fprintf('  beat %2d: %6.1f %6.1f %6.1f %6.1f\n', k, hr_noisy(k), y1(k), y2(k), hr_beats(k));
end
n_show = 45; % beats shown
beat_no = 1 : n_show; % beat numbers (1-based, as printed)
figure('Position', [100 100 1400 450]);
colororder(gcf, line_colors);
plot(beat_no, hr_noisy(1:n_show), 'o-', 'Color', [0.7 0.7 0.7], 'MarkerFaceColor', [0.7 0.7 0.7]); hold on
plot(spikes, hr_noisy(spikes), 'ro', 'MarkerSize', 10);
plot(beat_no, y1(1:n_show), 'LineWidth', 2);
plot(beat_no, y2(1:n_show), '--', 'LineWidth', 2);
xlabel('beat number'); ylabel('heart rate (bpm)');
title('On a steady heart rate both smoothers remove the spikes and give the same output (ecg\_0005)');
legend('heart rate with outliers', 'corrupted beats', 'hr\_smoother', 'hr\_smoother\_conditional', ...
    'Location', 'northeastoutside', 'FontSize', 9);
grid on

%%
% Gray: the series with the three corrupted beats; blue and orange (dashed): the two smoothers, on top
% of each other.
%
%% Outliers of a changing heart rate: global or local reference
% A synthetic beat-to-beat heart rate of 240 beats: 70 bpm at rest, a ramp to 140 bpm (beats 61 to 121),
% a plateau at 140 bpm (exercise) and a recovery to 100 bpm, with a respiratory modulation of +/-3 bpm
% (period 4.3 beats). Two outliers are added: a false R-peak at rest (beat 31, the rate doubled) and a
% missed R-peak during exercise (beat 151, the rate halved). The thresholds are those used above.
%
% The figure: (top) the series and the two smoothers; (bottom) the error of each smoother, its output
% minus the genuine series (without the outliers). What to look for: the median of the whole series
% is about 114 bpm, so `hr_smoother` rewrites more than 100 genuine beats at rest and during exercise
% (each is 25 bpm or more from that median), erasing their respiratory modulation, while the false beat
% at rest (139 bpm, less than 25 bpm from the median) is missed and stays in the series. The local
% median of `hr_smoother_conditional` follows the trend: it changes only the two outliers.
n_beats = 240;
beats = 0 : n_beats - 1; % 0-based beat index (as in Python)
hr_genuine = interp1([0 60 120 180 n_beats - 1], [70 70 140 140 100], beats); % bpm: rest, ramp,
hr_genuine = hr_genuine + 3 * sin(2 * pi * beats / 4.3); % exercise, recovery; respiration +/-3 bpm
hr_ramp = hr_genuine;
false_beat = 31; missed_beat = 151; % 1-based (30 and 150 in Python)
hr_ramp(false_beat) = 2 * hr_genuine(false_beat); % a false R-peak halves the RR interval
hr_ramp(missed_beat) = hr_genuine(missed_beat) / 2; % a missed R-peak doubles it
z1 = hr_smoother(hr_ramp, excluded, half_window);
z2 = hr_smoother_conditional(hr_ramp, excluded, half_window);
z1 = z1(:)'; z2 = z2(:)';
ch1 = find(z1 ~= hr_ramp);
ch2 = find(z2 ~= hr_ramp);
fprintf('median of the series %.1f bpm\n', median(hr_ramp));
fprintf('hr_smoother changes %d beats, largest error %.1f bpm\n', length(ch1), max(abs(z1 - hr_genuine)));
fprintf('hr_smoother_conditional changes %d beats (numbers %s), largest error %.1f bpm\n', length(ch2), ...
    strjoin(arrayfun(@num2str, ch2, 'UniformOutput', false), ', '), max(abs(z2 - hr_genuine)));
figure('Position', [100 100 1400 650]);
colororder(gcf, line_colors);
ax1 = subplot(5, 1, 1 : 3);
plot(beats + 1, hr_ramp, 'o-', 'Color', [0.7 0.7 0.7], 'MarkerSize', 3); hold on
plot([false_beat missed_beat], hr_ramp([false_beat missed_beat]), 'ro', 'MarkerSize', 10);
plot(beats + 1, z1, 'LineWidth', 1.5);
plot(beats + 1, z2, '--', 'LineWidth', 1.5);
yline(median(hr_ramp), 'k:', 'LineWidth', 1);
ylabel('heart rate (bpm)');
title('When the heart rate changes, a global reference rewrites genuine beats and misses an outlier');
legend('heart rate with two outliers', 'false / missed R-peak', 'hr\_smoother', 'hr\_smoother\_conditional', ...
    'median of the series', 'Location', 'northeastoutside', 'FontSize', 9);
grid on
ax2 = subplot(5, 1, 4 : 5);
plot(beats + 1, z1 - hr_genuine, 'LineWidth', 1.2); hold on
plot(beats + 1, z2 - hr_genuine, '--', 'LineWidth', 1.5);
ylabel('output - genuine (bpm)'); xlabel('beat number');
legend(sprintf('hr\\_smoother (%d beats changed)', length(ch1)), ...
    sprintf('hr\\_smoother\\_conditional (%d beats changed)', length(ch2)), 'Location', 'northeastoutside', ...
    'FontSize', 9);
grid on
linkaxes([ax1 ax2], 'x');
ax2.Position([1 3]) = ax1.Position([1 3]); % the same width as the top panel

%%
% The spike of the bottom panel (about 70 bpm at beat 31) is the false beat left in place by
% `hr_smoother`; its small errors elsewhere are the respiratory modulation replaced by local medians.
% The errors of `hr_smoother_conditional` at beats 31 and 151 are those of the local median that
% replaces the outliers (a few bpm).
%
%% Heart rate fragmentation
% `hrf` takes the beat times in s, here the R-peaks above (all taken as sinus beats, there are no beat
% annotations), excludes the NN intervals outside (0.3 s, 1.5 s) as outliers (the bounds of Costa et
% al.) and rounds the times to the sampling period 1/fs. An inflection point is a beat at which the NN
% increments change sign (or start or stop changing). `heart_rate_fragmentation` is an alias of `hrf`
% with the same arguments and outputs.
beat_times = (r_peaks - 1) / fs; % s, from the first sample (as in Python)
nn_min = 0.3; nn_max = 1.5; % s: NN interval bounds
[pip, ials, pss, pas, info] = hrf(beat_times, [], nn_min, nn_max, 1 / fs);
fprintf('PIP %.1f %%, IALS %.3f, PSS %.1f %%, PAS %.1f %%\n', pip, ials, pss, pas);
fprintf('%d inflection points over %d analyzed beats\n', info.n_ip, info.n_beats_analysed);
pip2 = heart_rate_fragmentation(beat_times, [], nn_min, nn_max, 1 / fs);
fprintf('heart_rate_fragmentation gives the same PIP: %s\n', mat2str(pip2 == pip));

%% What the fragmentation indexes measure
% Two NN series give the indexes a reference: a synthetic respiratory sinus arrhythmia (the median NN
% interval of the record plus a sinusoid of +/-40 ms and period 8 beats, the smooth autonomic modulation
% of a healthy heart), whose heart rate changes direction only twice per breath, and an alternating
% series (the record's NN intervals plus and minus 20 ms on alternate beats), which changes direction at
% every beat. The series are turned into beat times (cumulative sums, from the first R-peak) and given
% to `hrf` with the same bounds.
%
% The figure shows the first 60 NN intervals of each series, with its inflection points (red circles).
% What to look for: the inflection points become denser and PIP rises from the respiratory modulation
% (one inflection point every 4 beats, PIP 25 %) to the recorded series to the alternating series, and
% only the alternating series has a large PAS (runs of beat-to-beat alternation).
nn = rr; % s, NN intervals of the record
n_nn = length(nn);
nn_rsa = median(nn) + 0.040 * sin(2 * pi * (0 : n_nn - 1) / 8); % s: +/-40 ms, 8 beats
nn_alt = nn + 0.020 * (-1) .^ (0 : n_nn - 1); % +/-20 ms on alternate beats
names = {'respiratory sinus arrhythmia (synthetic)', 'recorded NN intervals', ...
    'alternating (+/-20 ms on alternate beats)'};
series = {nn_rsa, nn, nn_alt};
n_nn_show = 60; % NN intervals shown
figure('Position', [100 100 1400 800]);
colororder(gcf, line_colors);
for k = 1 : 3
    v = series{k};
    times = beat_times(1) + [0 cumsum(v)]; % s
    [p, ~, ~, q, inf] = hrf(times, [], nn_min, nn_max, 1 / fs);
    ip = inf.ip_index(:)' - 1; % NN interval ending at each inflection-point beat (1-based beats)
    ip = ip(ip <= n_nn_show);
    fprintf('%-42s: PIP %5.1f %%, PAS %5.1f %%\n', names{k}, p, q);
    subplot(3, 1, k);
    plot(1 : n_nn_show, 1000 * v(1:n_nn_show), 'o-', 'Color', [0.4 0.4 0.4], 'MarkerSize', 3); hold on
    plot(ip, 1000 * v(ip), 'ro', 'MarkerSize', 7);
    title(sprintf('%s: PIP %.0f %%, PAS %.0f %%', names{k}, p, q));
    ylabel('NN (ms)'); grid on
    if k == 1
        legend('NN interval', 'inflection point', 'Location', 'northeastoutside', 'FontSize', 9);
    end
end
xlabel('NN interval number');
sgtitle('The more often the heart rate changes direction, the higher the fragmentation (PIP, PAS)');

%%
% The deep dip and peak of the recorded and alternating series (NN intervals 39 and 40) are the premature
% beat and its compensatory pause; with beat annotations they would be excluded through is_sinus, with
% the segments around them.

%% Heart rate variability
% Heart rate variability (HRV) tells how much the intervals change, the fragmentation how often they change
% direction. `hrv` (and its alias `heart_rate_variability`) computes the HRV measures from the same beat times: here
% SDNN, the standard deviation of the NN intervals (ms), and RMSSD, the root mean square of the differences between
% successive intervals (ms). HRV is defined on the intervals between sinus beats, so the premature beat is given to
% `hrv` as a non-sinus beat (`is_sinus`), which excludes the interval before it and the one after it.
%
% The figure shows the difference between each interval and the one before it. What to look for: the three
% differences that involve the premature beat (in red) are 340 to 670 ms, against 4 ms for the median of the others.
% RMSSD is computed from the squares of the differences, so these three alone multiply it by three, from 23.2 to
% 70.5 ms; SDNN increases from 24.1 to 44.9 ms. The smaller irregularities around intervals 14 and 17 (up to 144 ms)
% are kept: they are not flagged here, and they show that RMSSD must always be read with a plot of the intervals.
is_sinus = true(1, length(r_peaks));
is_sinus(k_pb) = false; % the premature beat
all_beats = hrv(beat_times, [], nn_min, nn_max, 1 / fs);
[sinus, hrv_info] = hrv(beat_times, is_sinus, nn_min, nn_max, 1 / fs);
fprintf('all the beats          : SDNN %.1f ms, RMSSD %.1f ms\n', all_beats.sdnn, all_beats.rmssd);
fprintf('premature beat excluded: SDNN %.1f ms, RMSSD %.1f ms\n', sinus.sdnn, sinus.rmssd);
alias = heart_rate_variability(beat_times, is_sinus, nn_min, nn_max, 1 / fs);
fprintf('heart_rate_variability gives the same RMSSD: %s\n', mat2str(alias.rmssd == sinus.rmssd));

step = 1000 * diff(rr); % ms: difference between each interval and the one before it
kept = hrv_info.pair_valid; % the differences between two accepted intervals
number = 2 : length(rr); % number of the interval that ends each difference
figure('Position', [100 100 1400 400]);
stem(number, step, 'Marker', 'none', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'HandleVisibility', 'off'); hold on
plot(number(kept), step(kept), 'o', 'Color', [0.4 0.4 0.4], 'MarkerSize', 4, 'MarkerFaceColor', [0.4 0.4 0.4]);
plot(number(~kept), step(~kept), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('NN interval number');
ylabel('successive difference (ms)');
title(sprintf('One premature beat raises RMSSD from %.0f to %.0f ms', sinus.rmssd, all_beats.rmssd));
legend('between sinus intervals', 'with the premature beat', 'Location', 'northeastoutside', 'FontSize', 9);
grid on

%%
% The measures of the frequency domain, the Poincaré plot, the entropies and the other ones that `hrv` gives are the
% subject of example_heart_rate_variability.
