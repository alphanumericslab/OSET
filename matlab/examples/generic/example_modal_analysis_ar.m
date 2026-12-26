% example_modal_analysis_ar - Oscillatory modes of a signal in a sliding window:
%   AR modal analysis (modal_analysis_ar) and least-squares linear dynamics
%   (linear_dynamics_identify_ls), on a synthetic resonance and on a real
%   heart rate series.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_modal_analysis_ar.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Oscillatory modes of a signal in a sliding window: AR modal analysis and least-squares linear dynamics
% Many physiological series are driven oscillations: the heart rate oscillates with respiration (about 0.25 Hz at
% rest) and with the baroreflex (the Mayer waves, about 0.1 Hz). A spectrum shows where the power is; a modal
% analysis asks a different question: is the series, locally, one damped oscillator, and with which frequency and
% decay time?
%
% * `modal_analysis_ar` fits an autoregressive (AR) model in every window and expands its transfer function in
%   partial fractions: each pair of complex conjugate poles is a damped sinusoid with a frequency, a decay time
%   and a share of the modal power. The largest share (the *dominance*) is compared with that of shuffled
%   surrogates, because an AR fit returns poles for white noise too.
% * `linear_dynamics_identify_ls` fits $x(n+1) = A(n)\,x(n)$ by least squares in every window; the eigenvalues of
%   $A$ are the same kind of modes, for a multichannel signal (here the delay embedding of the series).
%
% What to look for: both methods follow the resonance of the synthetic signal as it jumps from 0.25 to 0.10 Hz;
% in the real heart rate the dominant mode moves between the low-frequency and the respiratory bands, and exceeds
% the surrogate threshold in only part of the windows.

clear
close all
clc

%% A resonance that changes its frequency
% White noise drives a second-order resonance with poles $r\,e^{\pm j 2\pi f_0/f_s}$, $r = 0.97$, sampled at
% $f_s = 4$ Hz: $f_0 = 0.25$ Hz during the first 400 s and 0.10 Hz during the next 400 s. Its decay time is
% $-1/(f_s \ln r) = 8.2$ s. The amplitude is unitless.
fs = 4.0; % Hz
r0 = 0.97;
n_half = 1600; % samples (400 s)
e = randn(1, 2 * n_half);
f0 = [0.25, 0.10]; % Hz
x = [];
for k = 1 : 2
    x = [x, filter(1, [1, -2 * r0 * cos(2 * pi * f0(k) / fs), r0^2], e((k - 1) * n_half + 1 : k * n_half))]; %#ok<AGROW>
end
t = (0 : numel(x) - 1) / fs; % s
f_true = 0.10 + 0.15 * (t < n_half / fs);

%% AR modal analysis
% AR models of order 4 (Burg's method) in windows of 240 samples (60 s), every 10 s, with 5 surrogates. The time
% of a window is its middle.
order = 4;
wlen = 240;
step = 40;
modes = modal_analysis_ar(x, fs, order, wlen, step, 'burg', 5);
t_ar = (modes.last - 1 - (wlen + order - 1) / 2) / fs; % s, middle of each window
f_ar = modes.dominant_freq;
fprintf('surrogate threshold of the dominance (99th percentile): %.2f\n', modes.dominance_threshold);
fprintf('windows above the threshold: %.0f %%\n', 100 * mean(modes.dominance > modes.dominance_threshold));

%% The same modes from least-squares linear dynamics
% The series is embedded in two dimensions, $[x(n), x(n-1)]$: a second-order resonance is then a first-order
% vector process, and the angle of the first eigenvalue of its transition matrix is the frequency of the mode.
embedded = [x(2 : end); x(1 : end - 1)];
[A, eigenvalues, Q, last] = linear_dynamics_identify_ls(embedded, wlen, step);
t_ls = (last - wlen / 2) / fs; % s, middle of each window (one sample of embedding delay)
f_ls = abs(angle(eigenvalues(1, :))) * fs / (2 * pi); % Hz
tau_ls = -1 ./ (fs * log(abs(eigenvalues(1, :)))); % s

%% Frequency of the dominant mode
% The frequency of the resonance (black), the dominant mode of the AR modal analysis (blue) and the mode of the
% least-squares dynamics (red), in Hz, against the time of the window middle. What to look for: both estimates
% sit on 0.25 Hz, then on 0.10 Hz, and cross from one to the other within one window length (60 s) around the
% change at 400 s.
figure('Position', [100, 100, 1000, 350]);
plot(t, f_true, 'k'); hold on
plot(t_ar, f_ar, 'b.-');
plot(t_ls, f_ls, 'r.--');
xlabel('time (s)');
ylabel('frequency (Hz)');
ylim([0, 0.5]);
title('Both methods follow the jump of the resonance frequency');
legend('resonance frequency', 'modal\_analysis\_ar: dominant mode', 'linear\_dynamics\_identify\_ls: first eigenvalue', ...
    'Location', 'northeast');
grid on

%% Dominance against the surrogates
% The share of the dominant mode in the modal power (blue, unitless) and the 99th percentile of the same quantity
% over the shuffled surrogates (red dashed). What to look for: the blue curve stays close to 1, also through the
% change at 400 s, where the model follows the transition with one pair of poles at an intermediate frequency: a
% resonance is a single mode. The red threshold is itself high (0.9 or more): with only four poles, white noise
% often seems to have a dominant mode, which is why the dominance is read against surrogates and not on its own.
figure('Position', [100, 100, 1000, 300]);
plot(t_ar, modes.dominance, 'b.-'); hold on
yline(modes.dominance_threshold, 'r--');
xlabel('time (s)');
ylabel('share of the modal power');
ylim([0, 1.05]);
title('One mode carries the modal power of the resonance');
legend('dominance of the signal', 'surrogate threshold (99th percentile)', 'Location', 'southwest');
grid on

%% A real heart rate series
% Lead 1 of the sample record ecg_0005 (QT Database, 15 min at 250 Hz, in mV). The R-peaks are detected
% (`peak_det_local_search`, two rounds from 1.2 Hz), the instantaneous heart rate $60/RR$ (beats per minute) is
% interpolated at 4 Hz and band-pass filtered between 0.04 and 0.5 Hz, the band of the short-term heart rate
% variability.
rec = load('ecg_0005.mat');
fs_ecg = rec.fs;
ecg = butterworth_filter_zero_phase(rec.data(1, :), fs_ecg, [1, 40], btype='bandpass', order=2);
[~, peak_indexes] = peak_det_local_search(ecg, 1.2 / fs_ecg, [], 2);
peak_indexes = peak_indexes(:)' - 1; % 0-based sample positions, as in the Python twin
rr = diff(peak_indexes) / fs_ecg; % s
t_beats = peak_indexes(2 : end) / fs_ecg; % s
t_hr = (ceil(t_beats(1) * fs) : floor(t_beats(end) * fs)) / fs; % s, 4 Hz grid
hr = butterworth_filter_zero_phase(interp1(t_beats, 60 ./ rr, t_hr), fs, [0.04, 0.5], btype='bandpass', order=2); % bpm

%% Modes of the heart rate
% AR models of order 8 in windows of 60 s, every 10 s, with 5 surrogates.
order_hr = 8;
modes_hr = modal_analysis_ar(hr, fs, order_hr, wlen, step, 'burg', 5);
t_modes = t_hr(1) + (modes_hr.last - 1 - (wlen + order_hr - 1) / 2) / fs; % s
f_hr = modes_hr.dominant_freq;
above = modes_hr.dominance > modes_hr.dominance_threshold;
fprintf('heart rate: median dominant frequency %.2f Hz; %.0f %% of the windows above the surrogate threshold (%.2f)\n', ...
    median(f_hr, 'omitnan'), 100 * mean(above), modes_hr.dominance_threshold);

%% Dominant mode of the heart rate
% Top: the heart rate oscillations (bpm, band 0.04 to 0.5 Hz). Bottom: the frequency of the dominant mode of each
% window (Hz); filled markers are the windows whose dominance exceeds the surrogate threshold. The gray band is
% the low-frequency band (0.04 to 0.15 Hz) and the green band the high-frequency, respiratory band (0.15 to
% 0.4 Hz). What to look for: the heart rate is not a single oscillator: the dominant mode alternates between the
% two bands, and most of the windows that pass the surrogate test (filled) are in the low-frequency band.
figure('Position', [100, 100, 1000, 600]);
subplot(2, 1, 1);
plot(t_hr, hr, 'b');
ylabel('heart rate oscillation (bpm)');
title('Heart rate of ecg\_0005, band 0.04-0.5 Hz');
grid on
subplot(2, 1, 2);
span = [t_hr(1), t_hr(end)];
patch(span([1, 2, 2, 1]), [0.04, 0.04, 0.15, 0.15], 0.85 * [1, 1, 1], 'EdgeColor', 'none'); hold on
patch(span([1, 2, 2, 1]), [0.15, 0.15, 0.4, 0.4], [0.84, 0.94, 0.84], 'EdgeColor', 'none');
plot(t_modes(~above), f_hr(~above), 'bo');
plot(t_modes(above), f_hr(above), 'bo', 'MarkerFaceColor', 'b');
xlabel('time (s)');
ylabel('frequency (Hz)');
ylim([0, 0.5]);
xlim(span);
title('The dominant mode alternates between the LF and HF bands');
legend('LF band (0.04-0.15 Hz)', 'HF band (0.15-0.4 Hz)', 'dominant mode, below the threshold', ...
    'dominant mode, above the threshold', 'Location', 'northeast', 'NumColumns', 2);
grid on
linkaxes(findall(gcf, 'Type', 'axes'), 'x');
