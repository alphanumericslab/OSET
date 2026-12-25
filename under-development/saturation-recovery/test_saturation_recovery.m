% A test script for saturation_recovery(), which recovers saturated signals by iterative band-limited filtering
% Reza Sameni, 2024
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

%% Recovery of a saturated (clipped) band-limited signal
% Amplifier saturation (clipping) is common in biomedical recordings with large artifacts or
% baseline drifts. If the clean signal is band-limited and only a small fraction of its samples is
% clipped, the clipped samples can be recovered: the unclipped samples are a nonuniform sampling of
% the band-limited signal, which determines it uniquely. `saturation_recovery` recovers them
% iteratively: the signal is lowpass filtered (projection on the band-limited signals), the
% unclipped samples are restored to their measured values, and the clipped samples are kept beyond
% the saturation levels; the iterations converge to a band-limited signal consistent with the data.
%
% What to look for: the recovered signal exceeds the saturation levels where the original signal
% was clipped, and reproduces the peaks of the original waveform. Try fewer iterations or a lower
% cut-off frequency.

close all
clear
clc

% Load signal from file (to be replaced with an arbitray signal) 
% datafilename = 'doppler_ultrasound_p55v1_2_725985530069.wav';
% [x, fs] = audioread(datafilename, 'native');
% x = double(x(:)'); % Convert to double

addpath(fileparts(mfilename('fullpath'))); % saturation_recovery (under-development/saturation-recovery)

%% A clipped signal
% A PPG-like signal (two harmonics of 1.2 Hz) clipped at $\pm 9.95$.
% a synthetic PPG-like signal clipped at +-9.95 is used instead
fs = 250; tt = (0 : 20*fs - 1) / fs;
x = 12 * sin(2*pi*1.2*tt) + 4 * sin(2*pi*2.4*tt + 0.5);
x = min(max(x, -9.95), 9.95);

%% Recovery
% 25 iterations with a lowpass cut-off at 8 Hz (normalized by the sampling frequency); `verbose`
% prints the progress.
n_itr = 25; % Number of iterations
% th = 28000; % Saturation threshold
th = 9.95; % Saturation threshold
% fu = 750.0 / fs; % High cutoff frequency normalized by sampling frequency
fu = 8.0 / fs; % High cutoff frequency normalized by sampling frequency
fl = [] / fs; % High cutoff frequency normalized by sampling frequency
th_bottom_end = []; % Lower bound for saturated values after recovery. By defult: `th_bottom - 0.25 * abs(th_bottom)`
th_top_end = []; % Upper bound for saturated values after recovery. By default: `th_top + 0.25 * abs(th_top)`
verbose = true; 
y = saturation_recovery(x, -th, th, n_itr, fl, fu, [], [], verbose);

%% Results
% PLOT
t = (0 : length(x) - 1) / fs;
figure
plot(t, y, 'DisplayName', 'Filtered signal')
hold on
plot(t, x, 'DisplayName', 'Input signal')
grid on
legend show
xlabel('Time (s)')
ylabel('Amplitude')
set(gca, 'fontsize', 16)
