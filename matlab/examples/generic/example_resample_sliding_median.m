% example_resample_sliding_median - From irregular beat times to a uniform
%   heart-rate series with resample_sliding_median: outliers rejected and gaps
%   left empty, where an interpolation follows the outliers and bridges the gaps.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_resample_sliding_median.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% From irregular beat times to a uniform heart-rate series
% A beat-to-beat heart rate has one value per beat, at irregular instants. Spectral analysis, comparison with
% another signal or a trend display need it on a uniform time grid. The usual interpolation passes through every
% value, so one misdetected beat becomes a spike of the resampled series, and it draws a line across any gap, as
% if the heart rate were known there. `resample_sliding_median` takes, for every output time, the median of the
% values within a time window: isolated outliers do not move a median, and an output time with no value in its
% window is NaN. It also returns the number of values in each window, a direct measure of how well supported each
% output sample is.
%
% The example uses the heart rate of a 15 min Holter ECG, which has one premature beat, and adds the two usual
% defects of a real pipeline: a few missed detections and a period of signal loss.
%
% What to look for: the premature beat and the missed beats are spikes of the interpolated series and leave no
% trace in the sliding median; over the signal loss the interpolation invents a straight line and the median
% returns NaN; the count of beats per window falls where the series is less reliable.

clear
close all
clc

%% Beat-to-beat heart rate with the defects of a real pipeline
% The R peaks of the first lead of ecg_0005 (QT Database, 2-lead Holter ECG, 15 min at 250 Hz, in mV) are detected
% after a 5 to 40 Hz band-pass filter. Three detections are then removed (missed beats: the interval that spans
% a missed beat is twice as long, so the heart rate is halved), as well as all the beats between 150 and 175 s
% (signal loss). The heart rate of each interval (beats/min) is placed at the time of the beat that ends it;
% intervals longer than 3 s (below 20 beats/min) are not heart beats and are left out.
rec = load('ecg_0005.mat');
fs = rec.fs; % Hz
ecg = butterworth_filter_zero_phase(rec.data(1, :), fs, [5, 40], btype='bandpass', order=2);
[~, peaks] = peak_det_local_search(ecg, 1.2 / fs, 1, 2);
t_beats = (peaks(:)' - 1) / fs; % s
missed = [81, 141, 261]; % detections removed (1-based beat numbers)
keep = true(size(t_beats));
keep(missed) = false;
keep(t_beats > 150 & t_beats < 175) = false;
t_beats = t_beats(keep);
rr = diff(t_beats); % s
valid = rr <= 3.0;
t_hr = t_beats(2 : end);
t_hr = t_hr(valid); % s
hr = 60.0 ./ rr(valid); % beats/min
fprintf('%d heart-rate values in %.0f s; median %.1f beats/min, range %.0f to %.0f beats/min\n', ...
    numel(hr), t_hr(end) - t_hr(1), median(hr), min(hr), max(hr));

%% Resampling on a 1 s grid
% The sliding median with a 10 s window (about 13 beats), and for comparison the linear interpolation of the
% same values on the same grid. `count` is the number of beats in the window of each output sample.
dt = 1.0; % s
wlen = 10.0; % s
[hr_median, t_grid, count] = resample_sliding_median(hr, t_hr, dt, wlen);
hr_linear = interp1(t_hr, hr, t_grid);
empty = isnan(hr_median);
fprintf('%d output samples from %.2f to %.2f s; %d are NaN (from %.1f to %.1f s)\n', numel(t_grid), t_grid(1), ...
    t_grid(end), sum(empty), min(t_grid(empty)), max(t_grid(empty)));
fprintf('range of the interpolated series: %.0f to %.0f beats/min\n', min(hr_linear), max(hr_linear));
fprintf('range of the sliding median:      %.0f to %.0f beats/min\n', min(hr_median), max(hr_median));

%% Outliers and the gap
% The first 300 s: the beat-to-beat values, their linear interpolation and the sliding median. What to look for:
% the premature beat near 30 s (a short interval followed by a long one: one value far above and one far below
% the trend) and the three missed beats (values near 40 beats/min) pull the interpolation away and leave the
% median where it was; between 150 and 175 s the interpolation is a straight line through nothing, and the
% median is absent (NaN) wherever its window, 5 s on each side, holds no beat.
show = t_grid <= 300;
figure('Position', [100, 100, 1000, 450]);
plot(t_hr(t_hr <= 300), hr(t_hr <= 300), '.', 'Color', 0.6 * [1 1 1]);
hold on
plot(t_grid(show), hr_linear(show), 'Color', [0 0.45 0.74], 'LineWidth', 1);
plot(t_grid(show), hr_median(show), 'Color', [0.85 0.1 0.1], 'LineWidth', 2);
xlabel('time (s)');
ylabel('heart rate (beats/min)');
title('Uniform resampling of a beat-to-beat heart rate');
legend('beat-to-beat heart rate', 'linear interpolation, 1 s grid', 'sliding median, 10 s window, 1 s grid', ...
    'Location', 'northeast');
grid on

%% How many beats support each output sample
% The number of beats in the window of each output sample, over the same 300 s. What to look for: about 13 beats
% per 10 s window in general; fewer at the two ends of the record, where the window is half outside, and on
% both sides of the signal loss; zero inside it, where the output is NaN. A threshold on this count is a simple
% way to keep only well supported samples.
figure('Position', [100, 100, 1000, 300]);
stairs(t_grid(show) - dt / 2, count(show), 'k');
xlabel('time (s)');
ylabel('beats in the window');
title('Number of beats in each 10 s window');
grid on
