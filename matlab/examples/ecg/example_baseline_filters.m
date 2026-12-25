% example_baseline_filters - ECG baseline wander estimates by median and mean
%   sliding windows, a zero-phase lowpass filter, a DFT filter and a Kalman
%   lowpass filter.
%
% Revision History:
%   2007: First release (testFilters)
%   2026: Renamed (snake_case); baseline_sliding_window,
%       baseline_sliding_window_twice, bp_filter_dft and lp_filter_kalman
%       replace BaseLine1, BaseLine2, BPFilter and KLPFilter.
%   2026: Teaching figures: the estimates split by family, a zoom on a
%       baseline jump, the corrected ECG over three beats, the edge artefact
%       of the DFT filter, and the RMS error of each method on an ECG with a
%       known added baseline (reference baseline removed by
%       baseline_knot_lines at R-peaks of peak_det_likelihood); units (mV)
%       and legends outside the data. Python twin:
%       python/examples/ecg/example_baseline_filters.py
%   2026: Renamed from test_baseline_filters (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2007
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG baseline wander estimates: median/mean sliding windows, lowpass, DFT and Kalman filters
% Baseline wander (a slow drift of the ECG caused by respiration, movements and electrode
% impedance changes) must be removed before most ECG analyses. Several baseline estimators of OSET
% are compared on the same ECG:
%
% * sliding median (`baseline_sliding_window`, 0.3 s): robust to the QRS complexes, which are shorter
%   than the window;
% * two cascaded sliding windows (`baseline_sliding_window_twice`, 0.3 and 0.6 s), with medians or
%   means: the second window smooths the steps of the first one;
% * a zero-phase lowpass filter (0.1 Hz), a DFT-domain lowpass filter (0.7 Hz) and a Kalman lowpass
%   filter (0.2 Hz).
%
% What to look for: how each estimate follows a fast baseline jump (zoom), what is left in the
% baseline-corrected ECG over a few beats, the edge artefact of the DFT filter (which treats the
% record as periodic), and, on an ECG with a known added baseline, the RMS error of each method. The
% baseline-corrected ECG is the ECG minus the estimate.

clear
close all
clc

%% Data
% Lead aVL of a 15-lead PTB ECG (sample record ecg_0011, 1 kHz, in mV), the first 15 s; its baseline
% jumps by about 0.6 mV between 3.3 and 4 s.
rec = load('ecg_0011.mat');
fs = rec.fs;
data = rec.data(5, 1:15000);
t = (0:length(data)-1)/fs;

%% Baseline estimates
% The window lengths and cut-off frequencies are the tuning values of the legacy demo.
names = {'median 0.3 s', 'median 0.3 s + median 0.6 s', 'mean 0.3 s + mean 0.6 s', 'zero-phase lowpass 0.1 Hz', ...
    'DFT lowpass 0.7 Hz', 'Kalman lowpass 0.2 Hz'};
colors = [0.122 0.467 0.706; 1 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741; 0.549 0.337 0.294]; % matplotlib's C0..C5
[b0, b1, b2, b3, b4, b5] = baselines(data, fs);
b = [b0(:)'; b1(:)'; b2(:)'; b3(:)'; b4(:)'; b5(:)']; % one estimate per row
grey = [0.6 0.6 0.6];

%% The six estimates over 15 s
% (a) The sliding-window estimates and (b) the lowpass estimates, on the ECG (grey).
%
% What to look for: all estimates follow the slow drift and the jump at 3.3-4 s; the 0.1 Hz lowpass
% is the slowest to follow the jump, and the DFT lowpass bends away at both ends of the record.
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
groups = {1:3, 4:6};
titles = {'(a) Sliding-window estimates', '(b) Lowpass estimates'};
for g = 1:2
    nexttile; hold on
    plot(t, data, 'Color', grey, 'LineWidth', 0.8);
    for k = groups{g}
        plot(t, b(k, :), 'Color', colors(k, :), 'LineWidth', 1.5);
    end
    grid on; box on
    ylabel('amplitude (mV)');
    title(titles{g}, 'FontWeight', 'normal');
    legend(['ECG', names(groups{g})], 'Location', 'northeastoutside');
end
xlabel('time (s)');
title(tl, 'Six baseline estimates of 15 s of lead aVL');

%% Zoom on the baseline jump
% 2.5-6.5 s, all six estimates on the ECG.
%
% What to look for: the median and mean windows follow the jump within about 0.3 s, but the single
% 0.3 s median also climbs onto the T waves (around 5 and 6 s), which are as long as its window; the
% second window of the cascades smooths these bumps. The 0.1 Hz lowpass lags the jump by more than
% a second, the Kalman lowpass by a few tenths of a second, and the DFT lowpass overshoots it
% slightly.
zoom = t >= 2.5 & t <= 6.5;
figure('Position', [50 50 1400 500]); hold on
plot(t(zoom), data(zoom), 'Color', grey, 'LineWidth', 1);
for k = 1:6
    plot(t(zoom), b(k, zoom), 'Color', colors(k, :), 'LineWidth', 1.5);
end
grid on; box on
xlabel('time (s)'); ylabel('amplitude (mV)');
legend(['ECG', names], 'Location', 'northeastoutside');
title('Around a baseline jump: windows follow it, the 0.1 Hz lowpass lags behind');

%% The baseline-corrected ECG over three beats
% The ECG minus three of the estimates (the cascaded medians, the 0.1 Hz lowpass and the Kalman
% lowpass), 3.5-6.5 s, just after the jump.
%
% What to look for: with the cascaded medians the TP segments return to zero right after the jump;
% with the 0.1 Hz lowpass the beat after the jump sits on a residual baseline of about 0.2 mV, which
% would bias ST-level measurements; the Kalman lowpass leaves a smaller residual (about 0.05 mV).
zoom = t >= 3.5 & t <= 6.5;
figure('Position', [50 50 1400 500]); hold on
for k = [2 4 6]
    plot(t(zoom), data(zoom) - b(k, zoom), 'Color', colors(k, :), 'LineWidth', 1.2);
end
yline(0, 'k', 'LineWidth', 0.8);
grid on; box on
xlabel('time (s)'); ylabel('amplitude (mV)');
legend(strcat('ECG - ', names([2 4 6])), 'Location', 'northeastoutside');
title('Baseline-corrected ECG after the jump: the lowpass corrections leave a residual baseline');

%% Edge artefact of the DFT filter
% The first and the last second of the record: the ECG, the DFT lowpass estimate and the cascaded
% median estimate.
%
% What to look for: the DFT filter treats the record as one period of a periodic signal, so the
% baseline levels at its two ends (about -1.5 mV at the start, -0.5 mV at the end) are smoothed
% into each other: its estimate bends towards their mean near both ends, by up to about 0.5 mV.
% The sliding windows have no such artefact.
figure('Position', [50 50 1400 450]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
sels = {t <= 1, t >= t(end) - 1};
titles = {'(a) The first second', '(b) The last second'};
for g = 1:2
    ax(g) = nexttile; hold on %#ok<SAGROW>
    plot(t(sels{g}), data(sels{g}), 'Color', grey, 'LineWidth', 1);
    for k = [5 2]
        plot(t(sels{g}), b(k, sels{g}), 'Color', colors(k, :), 'LineWidth', 1.8);
    end
    grid on; box on
    xlabel('time (s)');
    title(titles{g}, 'FontWeight', 'normal');
end
linkaxes(ax, 'y');
ylabel(ax(1), 'amplitude (mV)');
legend(ax(2), ['ECG', names([5 2])], 'Location', 'northwest');
title(tl, 'The DFT lowpass bends at both ends of the record (circular edge effect)');

%% A known baseline: the error of each method
% To measure the errors, a reference ECG with a flat baseline is made from another 15 s of the same
% lead (40-55 s): R-peaks by `peak_det_likelihood`, then the baseline removed by straight lines
% between knots 80 ms before each R-peak, in the PR segment (`baseline_knot_lines`, level averaged
% over 20 ms), a method independent of the six compared here. A known baseline is added: a 0.25 Hz
% respiration-like sinusoid of 0.25 mV and a 0.4 mV step at 9 s rising over about 0.2 s (an
% electrode movement). The six methods estimate it; the error is the estimate minus the added
% baseline (the small residual wander of the reference is counted as error too).
ref_raw = rec.data(5, 40001:55000);
[~, ~, r_peaks] = peak_det_likelihood(ref_raw, fs);
knots = r_peaks - round(0.08*fs); % 80 ms before the R-peaks, in the PR segment
ref = baseline_knot_lines(ref_raw, knots(knots >= 1), window = round(0.02*fs));
true_bl = 0.25*sin(2*pi*0.25*t) + 0.4./(1 + exp(-(t - 9)/0.04)); % mV
x_syn = ref + true_bl;
[e0, e1, e2, e3, e4, e5] = baselines(x_syn, fs);
err = [e0(:)'; e1(:)'; e2(:)'; e3(:)'; e4(:)'; e5(:)'] - true_bl;
inner = t >= 1 & t <= t(end) - 1;
rms_all = sqrt(mean(err.^2, 2));
rms_inner = sqrt(mean(err(:, inner).^2, 2));
for k = 1:6
    fprintf('%-28s RMS error %6.1f uV (whole record), %6.1f uV (1 s from the ends excluded)\n', ...
        names{k}, 1000*rms_all(k), 1000*rms_inner(k));
end

%% The errors on the known baseline
% (a) The ECG with the known baseline and the baseline itself; (b) the error of each method (its
% estimate minus the true baseline) over the record; (c) the RMS errors, over the whole record and
% with the first and last second excluded.
%
% What to look for: the cascaded medians have the smallest error; the single median is pulled up by
% every T wave; the 0.1 Hz lowpass cannot follow the 0.25 Hz respiration nor the step, and the
% Kalman lowpass lags both. All the errors also sit some 30-50 uV above zero: the median or mean of
% the ECG over a beat is not its PR level (the T waves raise it), so these estimators place the
% baseline slightly above the isoelectric line of the reference. The known baseline starts and ends
% at similar levels, so the DFT lowpass has little edge artefact here (compare with the real record
% above, whose ends differ by about 1 mV).
figure('Position', [50 50 1400 1000]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
nexttile; hold on
plot(t, x_syn, 'Color', [0.5 0.5 0.5], 'LineWidth', 0.8);
plot(t, true_bl, 'k', 'LineWidth', 2);
grid on; box on
xlabel('time (s)'); ylabel('amplitude (mV)');
legend('reference ECG + known baseline', 'known baseline', 'Location', 'northeastoutside');
title('(a) The test ECG: a flat-baseline ECG plus a respiration-like sinusoid and a step at 9 s', 'FontWeight', 'normal');
nexttile; hold on
for k = 1:6
    plot(t, 1000*err(k, :), 'Color', colors(k, :), 'LineWidth', 1.2);
end
yline(0, 'k', 'LineWidth', 0.8);
grid on; box on
xlabel('time (s)'); ylabel('error (uV)');
legend(names, 'Location', 'northeastoutside');
title('(b) Estimate minus known baseline', 'FontWeight', 'normal');
nexttile;
hb = bar(1:6, 1000*[rms_all rms_inner], 'grouped');
hb(1).FaceColor = [0.4 0.4 0.4]; hb(2).FaceColor = colors(1, :);
set(gca, 'XTick', 1:6, 'XTickLabel', names);
grid on; box on
ylabel('RMS error (uV)');
legend('whole record', '1 s from each end excluded', 'Location', 'northeastoutside');
title('(c) RMS error of each method', 'FontWeight', 'normal');
title(tl, 'A known baseline: the error of each estimate');

function [b0, b1, b2, b3, b4, b5] = baselines(x, fs)
% The six baseline estimates of x, in the order of names.
b0 = baseline_sliding_window(x, fs*.3, 'md');
b1 = baseline_sliding_window_twice(x, fs*.3, fs*.6, 'md');
b2 = baseline_sliding_window_twice(x, fs*.3, fs*.6, 'mn');
b3 = lp_filter_zero_phase(x, .1/fs);
b4 = bp_filter_dft(x, 0, .7/fs);
b5 = lp_filter_kalman(x, .2/fs, round(3*fs), round(0.5*fs)); % windows of the R adaptation (3 s) and innovation monitoring (0.5 s)
end
