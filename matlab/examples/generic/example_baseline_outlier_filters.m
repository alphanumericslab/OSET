% example_baseline_outlier_filters - Baseline wander removal and outlier (spike) filters on a 12-lead ECG.
%
%   A known baseline drift (a slow sine and a linear trend) is added to
%   lead II of a PTB-XL ECG and estimated by median filters
%   (baseline_filter), a trimmed moving mean (trimmed_filter), a Tikhonov
%   smoothness prior (smoothness_prior_filter_tikhonov), a polynomial fit
%   (polynomial_fit) and straight lines between knots placed before the QRS
%   complexes (baseline_knot_lines). Spikes are then added and removed by
%   the outlier filters (outlier_filter, outlier_filter_median).
%
% Revision History:
%   2026: First release. Python twin: python/examples/generic/example_baseline_outlier_filters.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Baseline wander removal and outlier (spike) filters on a 12-lead ECG
% The baseline wander of an ECG (respiration, electrode motion, sweat) is a slow drift, below about
% 0.5-1 Hz, under the P-QRS-T waves. Each method separates it from the ECG differently: sliding
% medians ignore the sharp QRS complexes; the smoothness prior finds the smoothest curve close to the
% signal; a polynomial follows a smooth trend over the whole record; the knot lines join the signal
% levels in the PR segments, where the ECG is close to isoelectric, and leave the ST-T waves
% untouched. Spikes (impulsive artifacts) are removed by comparing every sample with a local median
% or mean.
%
% What to look for: the RMS difference between each baseline estimate and the added drift (it also
% contains the record's own baseline wander), the corrected level at the knots (a few tens of uV at
% most: the knot level is the mean of several samples), and the spikes removed by both outlier filters:
% outlier_filter_median keeps the QRS complexes, while outlier_filter also clips a few of their sharp
% peaks (its threshold is on the first differences, which are large on the QRS complexes too). Try
% other window lengths, regularization weights and polynomial orders.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data
% Lead II of the 12-lead PTB-XL record ecg_0006 (10 s, fs = 500 Hz, in uV: 1000 per mV) with an
% added drift of 300 uV at 0.15 Hz (a breathing-like wander) and a linear trend of 100 uV/s.
rec = load('ecg_0006.mat');
fs = rec.fs;                         % Hz
s = double(rec.data(2, :));          % uV: lead II
t = (0:length(s)-1)/fs;              % s
drift = 300*sin(2*pi*0.15*t) + 100*t;   % uV
x = s + drift;
rms_to_drift = @(b) sqrt(mean(((b(:).' - drift) - mean(b(:).' - drift)).^2));

%% Baseline estimates
% baseline_filter 'MDMN' takes a moving median of 0.4 s (longer than a QRS complex, so that it
% ignores it) and smooths it by a moving mean of 0.6 s; trimmed_filter takes the mean of the central
% samples of a 1 s window (the 200 largest and smallest samples are discarded); the Tikhonov
% smoothness prior of second order with the weight 1e6 gives a curve with very small second
% differences; polynomial_fit fits a polynomial of order 4 to the whole record (enough for a sine of
% 1.5 cycles and a trend). The lower panel shows the difference between each estimate and the added
% drift (mean removed): what remains is the record's own wander and what each method lets through
% from the ECG waves.
w_median = round(0.4*fs) + 1;        % samples: odd, longer than a QRS complex
w_mean = round(0.6*fs) + 1;          % samples: smooths the median steps
w_trim = round(1.0*fs) + 1;          % samples: about one beat
n_trim = 200;                        % samples discarded at each end of the sorted window
lambda = 1e6;                        % Tikhonov weight: the larger, the smoother the baseline
poly_order = 4;
bl = {'baseline_filter (MDMN)', baseline_filter(x, 'MDMN', struct('wlen1', w_median, 'wlen2', w_mean));
    'trimmed_filter', trimmed_filter(x, 'trmean', w_trim, n_trim);
    'smoothness_prior_filter_tikhonov', smoothness_prior_filter_tikhonov(x, 2, lambda);
    'polynomial_fit', polynomial_fit(x, fs, poly_order)};
figure('Position', [100 100 1000 720]);
colororder(gcf, line_colors);
subplot(211); plot(t, x, 'color', 0.7*[1 1 1]); hold on
plot(t, drift, 'k', 'LineWidth', 1.5);
subplot(212); hold on
for k = 1:size(bl, 1)
    fprintf('%-34s RMS difference to the drift %6.1f uV\n', bl{k, 1}, rms_to_drift(bl{k, 2}));
    subplot(211); plot(t, bl{k, 2});
    e = bl{k, 2}(:).' - drift;
    subplot(212); plot(t, e - mean(e));
end
subplot(211); grid; xlabel('time (s)'); ylabel('uV');
legend(['ECG + drift'; 'added drift'; strrep(bl(:, 1), '_', '\_')], 'Location', 'northwest');
title('Baseline estimates: all follow the added drift (black) under the ECG');
subplot(212); grid; xlabel('time (s)'); ylabel('uV'); legend(strrep(bl(:, 1), '_', '\_'), 'Location', 'northwest');
title('Estimate minus the added drift: the record''s own wander and what each method takes from the ECG');

%% Straight lines between knots
% The R peaks are detected by peak_det_likelihood and a knot is placed 70 ms before each of them, in
% the PR segment. baseline_knot_lines joins the mean levels of the 5 samples (10 ms) ending at the
% knots by straight lines. The knot indexes are printed (1-based in MATLAB, 0-based in Python). The
% lower panel zooms on 3 s of the corrected ECG: the PR segments, at the knots, are at zero, and the
% ST segments and T waves keep their shape.
[~, ~, r_peaks] = peak_det_likelihood(s, fs);
knots = r_peaks - round(0.07*fs);    % samples: 70 ms before the R peaks
knot_window = 5;                     % samples (10 ms) averaged at every knot
[y_knots, b_knots] = baseline_knot_lines(x, knots, window=knot_window);
fprintf('knots: %s\n', mat2str(knots));
fprintf('%-34s RMS difference to the drift %6.1f uV\n', 'baseline_knot_lines', rms_to_drift(b_knots));
fprintf('corrected level at the knots (uV): %s\n', mat2str(round(y_knots(knots)*10)/10));
figure('Position', [100 100 1000 720]);
colororder(gcf, line_colors);
subplot(211); plot(t, x, t, b_knots, 'LineWidth', 1); hold on
plot(knots/fs, b_knots(knots), 'ko', 'MarkerFaceColor', 'k');
grid; xlabel('time (s)'); ylabel('uV'); legend('ECG + drift', 'knot-line baseline', 'knots', 'Location', 'northwest');
title('Knot-line baseline: straight lines between the levels of the PR segments');
subplot(212); plot(t, y_knots, 'LineWidth', 1); hold on
plot(knots/fs, y_knots(knots), 'ko', 'MarkerFaceColor', 'k'); yline(0, 'k:');
xlim([2 5]); grid; xlabel('time (s)'); ylabel('uV'); legend('corrected ECG', 'knots', 'Location', 'northeast');
title('Corrected ECG (zoom): the PR segments at zero, the ST-T waves untouched');

%% Spike removal
% Spikes of +-1500 uV are added to the corrected ECG every 0.73 s (alternating in sign). outlier_filter
% replaces the samples whose first difference exceeds the 99th percentile of the absolute first
% differences by the local median of 11 samples; outlier_filter_median replaces the samples farther
% than 500 uV from the median of a 7-sample window (14 ms, shorter than the QRS complex) and also
% returns a low-passed version (cutoff 0.1 of fs, i.e. 50 Hz). The lower panel shows what each filter
% leaves of the spikes or changes in the ECG: its difference from the spike-free ECG.
spikes = round(0.5*fs)+1 : round(0.73*fs) : length(t);   % samples
xs = y_knots;
xs(spikes) = xs(spikes) + 1500*(-1).^(0:length(spikes)-1);   % uV
half_wlen = 5;                       % samples: a window of 11 samples (22 ms)
diff_pct = 99;                       % percent: the largest 1% of the first differences
y_out = outlier_filter(xs, 'MEDIAN', half_wlen, diff_pct);
[y_med, y_med_lp] = outlier_filter_median(xs, 7, 500, 0.1);
names = {'with spikes', 'outlier_filter', 'outlier_filter_median'};
ys = {xs, y_out, y_med};
for k = 1:3
    fprintf('%-22s largest deviation from the spike-free ECG %7.1f uV\n', names{k}, max(abs(ys{k}(:).' - y_knots)));
end
figure('Position', [100 100 1000 720]);
colororder(gcf, line_colors);
subplot(211); plot(t, xs, 'color', 0.7*[1 1 1]); hold on
plot(t, y_med, 'LineWidth', 1);
xlim([0 3]); grid; xlabel('time (s)'); ylabel('uV');
legend('ECG with spikes', 'outlier\_filter\_median', 'Location', 'southwest');
title('Spike removal: the spikes (grey) are replaced by local medians, the QRS complexes are kept');
subplot(212); plot(t, y_out(:).' - y_knots, t, y_med(:).' - y_knots, 'LineWidth', 1);
xlim([0 3]); grid; xlabel('time (s)'); ylabel('uV');
legend('outlier\_filter', 'outlier\_filter\_median', 'Location', 'southwest');
title('Output minus the spike-free ECG: what is left of the spikes or changed in the ECG');
