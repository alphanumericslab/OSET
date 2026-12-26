% Test script for ecg_gen_warping
% 
% This script demonstrates the usage of the ecg_gen_warping function to generate
% synthetic ECG signals using the warping transformation from the phase to time domain.
% 
% Revision History:
%   2023: First release.
%   2026: Renamed from test_ecg_gen_warping (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic ECG by beat-wise time warping of randomized phase-domain Gaussian templates
% `ecg_gen_warping` generates a synthetic ECG beat by beat: for each beat, the Gaussian kernel
% parameters and the beat duration are varied randomly, the beat template is computed in the phase
% domain (a fixed number of phase bins), and it is warped in time to the duration of the beat
% (`warping_transform`). This produces realistic beat-to-beat variations of both the morphology and
% the heart rate.
%
% What to look for: the R-peaks fall where the phase crosses 0, and the phase wraps from π to -π
% between the T-wave and the next P-wave; the beats have slightly different shapes and durations, and
% a shorter beat has a steeper phase. Try other deviation fractions or another warping order.

close all
clear
clc

%% Model parameters
% 75 bpm with 10% of beat-wise variations of the heart rate and of the kernel parameters.
% The kernel amplitudes of `datasets/ecg-parameters-dataset` have no documented unit, so
% the ECG is plotted in the units of the parameter set.
% Load parameters
load('params_00001', 'params'); % Load ECG parameter settings
params = params{1}; % Assume params contains a cell array with a single structure

% Define parameters for ECG generation
p.alpha = params.a;
p.b = params.b;
p.theta = params.theta;
p.f = 75/60; % Average heart rate in Hz (BPM/60)
p.f_deviations = 0.1; % Percentage of beat-wise heart rate deviations (Hz)
p.delta_alpha = 0.1;
p.delta_theta = 0.1;
p.delta_b = 0.1;

%% Simulation
% 10 s at 1 kHz, 200 phase bins, cubic warping.
warping_order = 3; % Interpolation order for warping transformation

T = 10.0; % Desired duration of the synthetic ECG signal (seconds)
fs = 1000; % Sampling rate of the synthetic ECG signal (Hz)
phase_bins = 200; % Number of bins in the phase domain
N = round(T * fs); % Number of samples

% Generate synthetic ECG signal using ecg_gen_warping
[ecg, phi] = ecg_gen_warping(N, fs, p, phase_bins, warping_order);

%% Results
% The phase runs from -π to π in every beat and crosses 0 at the R-wave: the R-wave kernel of this
% parameter set is centered at 0.017 rad (2 ms after phase 0 at 75 bpm). It wraps from π to -π
% between the T-wave and the next P-wave.
time = (0 : N - 1) / fs;
r0 = find(phi(2 : end) >= 0 & phi(1 : end - 1) < 0) + 1; % samples where the phase crosses 0
wraps = find(diff(phi) < -pi) + 1; % first samples after the phase wraps
rr = diff(r0) / fs; % beat-to-beat intervals (s)
fprintf('%d beats; RR interval %.0f to %.0f ms (%.1f to %.1f bpm)\n', length(r0), 1000 * min(rr), ...
    1000 * max(rr), 60 / max(rr), 60 / min(rr));

% **Figure 1.** Four seconds of the ECG (top) and of its cardiac phase (bottom) on a shared time
% axis. Dashed lines and red markers: the samples where the phase crosses 0, which fall on the
% R-peaks; dotted lines and black crosses: the ±π wraps, between the T-wave and the next P-wave.
win = time >= 2 & time < 6;
rw = r0(win(r0)); ww = wraps(win(wraps));
CR = [0.84 0.15 0.16];
figure('Position', [50 50 1400 700]);
ax = gobjects(1, 2);
ax(1) = subplot(2, 1, 1);
plot(time(win), ecg(win));
hold on
plot(time(rw), ecg(rw), 'v', 'Color', CR, 'MarkerFaceColor', CR);
ylabel({'Amplitude', '(parameter-set units)'});
title('Synthetic ECG by beat-wise warping');
legend('ECG', 'Phase = 0', 'Location', 'northeastoutside');
ax(2) = subplot(2, 1, 2);
plot(time(win), phi(win), 'k');
hold on
plot(time(rw), phi(rw), 'o', 'Color', CR, 'MarkerFaceColor', CR);
plot(time(ww) - 0.5 / fs, pi * ones(1, length(ww)), 'kx', 'MarkerSize', 9);
yticks([-pi 0 pi]); yticklabels({'-\pi', '0', '\pi'});
ylabel('Phase (rad)');
xlabel('Time (s)');
legend('Phase', 'Phase = 0 (R-peak)', '\pm\pi wrap', 'Location', 'northeastoutside');
for m = 1 : 2
    axes(ax(m)); grid on
    for r = rw
        xline(time(r), '--', 'Color', CR, 'HandleVisibility', 'off');
    end
    for w = ww
        xline(time(w), ':', 'Color', 'k', 'HandleVisibility', 'off');
    end
end
linkaxes(ax, 'x');

% **Figure 2.** The complete beats against the time from their phase-0 sample (left; different
% durations) and against their cardiac phase (right): in the phase domain all the beats share the
% same axis, and the warping stretches or compresses each one to its own duration.
starts = [1, wraps];
ends = [wraps - 1, N];
figure('Position', [50 50 1400 500]);
ax = gobjects(1, 2);
ax(1) = subplot(1, 2, 1); hold on
ax(2) = subplot(1, 2, 2); hold on
for k = 2 : length(starts) - 1 % complete beats only
    s = starts(k); e = ends(k);
    r = s - 1 + find(phi(s : e) >= 0, 1);
    plot(ax(1), ((s : e) - r) / fs, ecg(s : e), 'LineWidth', 0.8);
    plot(ax(2), phi(s : e), ecg(s : e), 'LineWidth', 0.8);
end
xlabel(ax(1), 'Time from the phase-0 sample (s)');
ylabel(ax(1), 'Amplitude (parameter-set units)');
title(ax(1), 'Beats in time');
xticks(ax(2), [-pi -pi/2 0 pi/2 pi]); xticklabels(ax(2), {'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
xlabel(ax(2), 'Cardiac phase (rad)');
title(ax(2), 'The same beats in phase');
grid(ax(1), 'on'); grid(ax(2), 'on');
linkaxes(ax, 'y');

% **Figure 3.** The phase slope of each beat (top, rad/s: 2π divided by the beat duration) and the
% heart rate between consecutive phase-0 samples (bottom, bpm): a steeper phase is a faster beat.
dur = (ends(2 : end - 1) - starts(2 : end - 1) + 1) / fs; % durations of the complete beats (s)
figure('Position', [50 50 1400 600]);
ax = gobjects(1, 2);
ax(1) = subplot(2, 1, 1);
stem(2 : length(dur) + 1, 2 * pi ./ dur, 'filled');
ylabel('Phase slope (rad/s)');
title('Phase slope per beat');
grid on
ax(2) = subplot(2, 1, 2);
stem(2 : length(rr) + 1, 60 ./ rr, 'filled', 'Color', [0.85 0.33 0.10]);
ylabel('Heart rate (bpm)');
xlabel('Beat number');
title('Heart rate from the intervals between phase-0 samples');
grid on
linkaxes(ax, 'x');
