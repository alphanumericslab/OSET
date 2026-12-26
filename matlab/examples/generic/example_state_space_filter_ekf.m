% example_state_space_filter_ekf - Tracking the frequency of a sinusoid in noise,
%   across a gap, with the extended Kalman filter and smoother
%   state_space_filter_ekf.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_state_space_filter_ekf.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Tracking the frequency of a sinusoid with the extended Kalman filter and smoother
% A state-space model describes a signal by a hidden state that evolves by a known rule and is seen through a
% known observation function, both with noise. When the two functions are linear the Kalman filter is the best
% estimator of the state; when they are not, the extended Kalman filter (EKF) linearizes them around the current
% estimate at every sample. `state_space_filter_ekf` takes the two functions and their derivatives (or two
% matrices, for a linear model), the initial state with its covariance, and the noise covariances; it returns the
% filtered states (from the past samples), the smoothed states (from all the samples), and their covariances.
%
% The example is a classical nonlinear problem: a sinusoid whose frequency drifts, observed in noise with a gap.
% The state is the phase $\theta$ (rad) and its step per sample $\omega$ (rad/sample):
%
% $$\theta_{k+1} = \theta_k + \omega_k, \qquad \omega_{k+1} = \omega_k + w_k, \qquad y_k = \cos\theta_k + v_k .$$
%
% The dynamics are linear (given as a matrix) and the observation is not (given as a function with its
% derivative). The instantaneous frequency is $\omega f_s / 2\pi$.
%
% What to look for: the filter follows the frequency with a delay and a larger error after the gap, the smoother
% has neither; the model carries the phase through the gap, where the uncertainty grows; and the reported standard
% deviations are of the order of the actual errors.

clear
close all
clc

%% A sinusoid of drifting frequency, in noise, with a gap
% Synthetic signal (arbitrary units, a.u.), 10 s at 200 Hz: the frequency moves slowly between 4 and 6 Hz, the
% amplitude is 1, the white noise has a standard deviation of 0.3 a.u. (signal-to-noise ratio of about 7 dB) and
% the samples between 5.0 and 5.4 s (two cycles) are missing (NaN).
fs = 200.0; % Hz
T = 2000;
t = (0 : T - 1) / fs; % s
freq_true = 5.0 + sin(2 * pi * 0.15 * t); % Hz
step_true = 2 * pi * freq_true / fs; % rad/sample
phase_true = cumsum(step_true); % rad
noise_sd = 0.3; % a.u.
y = cos(phase_true) + noise_sd * randn(1, T);
gap = (t >= 5.0) & (t < 5.4);
y(gap) = NaN;

%% The model
% `f` is the matrix of the linear dynamics; `h` and `jac_h` are the observation function and its derivatives with
% respect to the state and to the observation noise. The process noise acts on both states: a small phase noise
% and the random walk of the phase step, whose standard deviation per sample (`step_sd`) sets how fast the
% frequency is allowed to change. The initial frequency is a guess of 4 Hz (the true one is 5 Hz) with a
% standard deviation of 2 Hz. The initial phase is taken as 0 rad with a standard deviation of 0.5 rad (the
% signal starts near a maximum): the linearization of the cosine holds over a fraction of a cycle only, and
% an extended Kalman filter started with an unknown phase (a standard deviation of pi rad) can lock on a
% wrong frequency.
A = [1 1; 0 1];
h = @(X, u, k) cos(X(1)); % noise-free observation of the state X = [phase; phase step]
jac_h = @(X, u, k) deal([-sin(X(1)), 0], 1); % derivatives with respect to the state and to the observation noise

phase_sd = 0.001; % rad per sample: phase noise
step_sd = 5e-4; % rad/sample per sample: random walk of the phase step
Q = diag([phase_sd ^ 2, step_sd ^ 2]);
R = noise_sd ^ 2; % a.u.^2
X0 = [0; 2 * pi * 4.0 / fs];
P0 = diag([0.5 ^ 2, (2 * pi * 2.0 / fs) ^ 2]);

[Xhat, Xsmooth, Phat, Psmooth, innovations] = state_space_filter_ekf(y, A, h, [], jac_h, X0, P0, Q, R);

freq_filter = Xhat(2, :) * fs / (2 * pi); % Hz
freq_smooth = Xsmooth(2, :) * fs / (2 * pi);
freq_filter_sd = sqrt(squeeze(Phat(2, 2, :)))' * fs / (2 * pi);
freq_smooth_sd = sqrt(squeeze(Psmooth(2, 2, :)))' * fs / (2 * pi);
settled = t >= 1.0;
rmse_filter = sqrt(mean((freq_filter(settled) - freq_true(settled)) .^ 2));
rmse_smooth = sqrt(mean((freq_smooth(settled) - freq_true(settled)) .^ 2));
fprintf('frequency error after the first second: filter %.3f Hz RMS, smoother %.3f Hz RMS\n', rmse_filter, rmse_smooth);
fprintf('mean reported standard deviation:       filter %.3f Hz, smoother %.3f Hz\n', ...
    mean(freq_filter_sd(settled)), mean(freq_smooth_sd(settled)));

%% Frequency: filter against smoother
% The true frequency, the filtered and the smoothed estimates, with a band of two reported standard deviations
% around each estimate; the gap is shaded. What to look for: the filter starts from the wrong guess and settles
% in about half a second; it then lags the true frequency, and its band widens during the gap, where no sample
% corrects the state. The smoother uses the samples on both sides: no lag, a narrower band, and the gap hardly
% shows.
figure('Position', [100, 100, 1000, 400]);
hold on
hg = patch([5.0 5.4 5.4 5.0], [2 2 7.5 7.5], 0.9 * [1 1 1], 'EdgeColor', 'none');
patch([t, fliplr(t)], [freq_filter - 2 * freq_filter_sd, fliplr(freq_filter + 2 * freq_filter_sd)], [0 0.45 0.74], ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
patch([t, fliplr(t)], [freq_smooth - 2 * freq_smooth_sd, fliplr(freq_smooth + 2 * freq_smooth_sd)], [0.85 0.1 0.1], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');
h0 = plot(t, freq_true, 'k', 'LineWidth', 2);
h1 = plot(t, freq_filter, 'Color', [0 0.45 0.74]);
h2 = plot(t, freq_smooth, 'Color', [0.85 0.1 0.1]);
ylim([2, 7.5]);
xlabel('time (s)');
ylabel('frequency (Hz)');
title('Frequency of the sinusoid tracked by the extended Kalman filter and smoother');
legend([hg, h0, h1, h2], 'missing samples', 'true frequency', 'filter (EKF), with 2 SD band', ...
    'smoother (EKS), with 2 SD band', 'Location', 'south', 'Orientation', 'horizontal');
grid on
box on

%% The signal across the gap
% The noisy samples, the noise-free sinusoid and its reconstruction $\cos\hat\theta$ from the smoothed phase,
% around the gap. What to look for: inside the gap there are no samples, and the reconstruction continues the
% oscillation at the frequency estimated on both sides, in step with the noise-free signal.
y_smooth = cos(Xsmooth(1, :));
y_clean = cos(phase_true);
rmse_gap = sqrt(mean((y_smooth(gap) - y_clean(gap)) .^ 2));
fprintf('reconstruction error inside the gap: %.3f a.u. RMS (amplitude of the sinusoid: 1 a.u.)\n', rmse_gap);

win = (t >= 4.4) & (t <= 6.0);
figure('Position', [100, 100, 1000, 400]);
hold on
hg = patch([5.0 5.4 5.4 5.0], [-2.2 -2.2 2 2], 0.9 * [1 1 1], 'EdgeColor', 'none');
h0 = plot(t(win), y(win), '.', 'Color', 0.5 * [1 1 1]);
h1 = plot(t(win), y_clean(win), 'k', 'LineWidth', 2);
h2 = plot(t(win), y_smooth(win), 'Color', [0.85 0.1 0.1]);
xlabel('time (s)');
ylabel('amplitude (a.u.)');
title('The model carries the phase through the gap');
legend([hg, h0, h1, h2], 'missing samples', 'noisy samples', 'noise-free sinusoid', 'smoothed reconstruction', ...
    'Location', 'southwest', 'NumColumns', 2);
grid on
box on
