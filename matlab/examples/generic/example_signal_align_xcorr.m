% example_signal_align_xcorr - Putting two recordings that were started at
%   different instants on a common time axis with signal_align_xcorr.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_signal_align_xcorr.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Putting two recordings on a common time axis
% Two devices that record the same activity are rarely started together, and their files have different lengths.
% Before the signals can be compared sample by sample, the delay between them has to be found and removed.
% `signal_align_xcorr` computes, for every lag up to `max_lag`, the correlation coefficient of the samples that
% overlap at that lag, takes the lag of the largest coefficient, and pads the two signals (with NaN by default) so
% that samples of equal index are simultaneous. The coefficient is normalized over the overlap, so the gains and
% the offsets of the two devices do not matter.
%
% The example uses the two leads of a Holter ECG. First a case with a known answer: the same lead "recorded" by a
% second device that starts 0.42 s later, stops earlier, and has another gain, an offset and its own noise. Then a
% case closer to practice: the two different leads, cut at different instants.
%
% What to look for: the known delay is found to the sample, whatever the gain and the offset; after alignment the
% beats of the two signals coincide and the padded parts are NaN; with two different leads the polarity matters,
% because the function looks for the largest (positive) correlation.

clear
close all
clc

%% Two devices, one signal
% From the sample record ecg_0005 (QT Database, 2-lead Holter ECG at 250 Hz, in mV): device A records 30 s of the
% first lead. Device B starts 105 samples (0.42 s) later and records 24 s of the same lead, with half the gain, an
% offset of 0.3 mV and white noise of 0.02 mV standard deviation.
rec = load('ecg_0005.mat');
fs = rec.fs; % Hz
lead_1 = rec.data(1, :); % mV
lead_2 = rec.data(2, :);
start_a = 2000; % samples before the first sample of device A
late = 105; % samples by which device B starts after device A
x = lead_1(start_a + 1 : start_a + 7500);
y = 0.5 * lead_1(start_a + late + 1 : start_a + late + 6000) + 0.3 + 0.02 * randn(1, 6000);

%% Alignment
% `max_lag` is the largest delay searched, here 1 s. `lag` is the delay of `y` relative to `x`: `x(n)` matches
% `y(n + lag)`, so a device B that starts 105 samples late gives a lag of -105. The fourth input, the smallest
% overlap accepted, keeps its default (half the shorter signal), and the padding value is NaN.
max_lag = floor(1.0 * fs); % samples
[x_aligned, y_aligned, lag, corr] = signal_align_xcorr(x, y, max_lag);
fprintf('lag: %d samples (%.0f ms); expected %d samples\n', lag, 1000 * lag / fs, -late);
fprintf('correlation coefficient at this lag: %.3f\n', corr);
fprintf('lengths: x %d, y %d -> aligned %d and %d samples\n', numel(x), numel(y), numel(x_aligned), numel(y_aligned));
half = floor(numel(x) / 2);
fprintf('NaN padding of y: %d samples at the start, %d at the end\n', sum(isnan(y_aligned(1 : half))), ...
    sum(isnan(y_aligned(half + 1 : end))));

%% Before and after
% The first 3 s of the two signals, on their own sample axes (top) and on the common axis (bottom); device B is
% drawn with its gain and offset undone, for the comparison only. What to look for: at the top the beats of
% device B come 0.42 s too early, since its file starts later; at the bottom they coincide, and device B has no
% samples (NaN, not drawn) during the 0.42 s before it started.
n_show = floor(3 * fs);
t_show = (0 : n_show - 1) / fs; % s
figure('Position', [100, 100, 1000, 550]);
subplot(2, 1, 1);
plot(t_show, x(1 : n_show), 'k');
hold on
plot(t_show, (y(1 : n_show) - 0.3) / 0.5, 'Color', [0.85 0.1 0.1]);
title('As recorded: each file starts at its own time zero');
ylabel('ECG (mV)');
legend('device A', 'device B (gain and offset undone)', 'Location', 'northeast');
grid on
subplot(2, 1, 2);
plot(t_show, x_aligned(1 : n_show), 'k');
hold on
plot(t_show, (y_aligned(1 : n_show) - 0.3) / 0.5, 'Color', [0.85 0.1 0.1]);
title('After signal\_align\_xcorr: common time axis');
xlabel('time from the start of the file (s)');
ylabel('ECG (mV)');
legend('device A', 'device B (gain and offset undone)', 'Location', 'northeast');
grid on

%% Two different leads: mind the polarity
% Now device B records the second lead, in which the QRS complex has the opposite polarity. The function selects
% the largest correlation coefficient, not the largest magnitude: given the lead as it is, it locks on a weaker
% resemblance at a wrong lag. Given the inverted lead, it finds the delay again, within 3 samples (12 ms): the
% dominant waves of two leads are not exactly simultaneous, so the lag between different leads is that of
% their waveforms, not only that of the clocks.
y_lead = lead_2(start_a + late + 1 : start_a + late + 6000);
[~, ~, lag_as_is, corr_as_is] = signal_align_xcorr(x, y_lead, max_lag);
[x_al2, y_al2, lag_inverted, corr_inverted] = signal_align_xcorr(x, -y_lead, max_lag);
fprintf('second lead as it is: lag %d samples, correlation %.2f\n', lag_as_is, corr_as_is);
fprintf('second lead inverted: lag %d samples, correlation %.2f (expected about %d)\n', lag_inverted, corr_inverted, -late);

figure('Position', [100, 100, 1000, 350]);
plot(t_show, x_al2(1 : n_show), 'k');
hold on
plot(t_show, y_al2(1 : n_show), 'Color', [0 0.45 0.74]);
xlabel('time from the start of the file (s)');
ylabel('ECG (mV)');
title('Two different leads aligned after inverting the second');
legend('lead 1 (device A)', 'lead 2, inverted (device B), aligned', 'Location', 'northeast');
grid on
