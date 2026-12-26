% example_exponential_fit_sliding - Local growth and decay rates of a signal with
%   exponential_fit_sliding: the time constants of a two-phase recovery curve,
%   with a causal and a centered window.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_exponential_fit_sliding.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Local growth and decay rates of a signal
% Many quantities change by a constant ratio per unit of time: a tracer that washes out, the envelope of a damped
% oscillation, a physiological variable that recovers after a stimulus, a count that grows. On a logarithmic scale
% such a signal is a straight line, whose slope is the rate $g$ of $x(t) = a\,e^{g t}$ (1/s); $1/|g|$ is the time
% constant and $\ln 2/|g|$ the half-life or doubling time. `exponential_fit_sliding` fits this line by least
% squares in a sliding window and returns the rate at every sample, so that a rate that changes with time can be
% followed.
%
% The example is a synthetic recovery curve with two phases, a fast decay (time constant 20 s) followed by a slow
% one (120 s), with multiplicative noise. The values are those of a quantity above its resting level, in arbitrary
% units (a.u.); the function needs a strictly positive signal, so a baseline must be subtracted first when there is
% one.
%
% What to look for: on a logarithmic axis the two phases are two straight lines; the estimated rate steps from the
% first slope to the second; the causal window reports the change late, by about half its length, and the centered
% window does not; a shorter window reacts faster and is noisier.

clear
close all
clc

%% A two-phase recovery curve
% Synthetic signal, 240 s at 2 Hz: from 100 a.u. the signal decays with a time constant of 20 s until t = 60 s,
% then with a time constant of 120 s. The noise is multiplicative (log-normal, 5 % standard deviation), as for a
% quantity measured with a constant relative error.
fs = 2.0; % Hz
T = 480;
t = (0 : T - 1) / fs; % s
t_change = 60.0; % s
tau_fast = 20.0; % s
tau_slow = 120.0; % s
rate_true = -1 / tau_slow * ones(1, T); % 1/s
rate_true(t < t_change) = -1 / tau_fast;
x_clean = 100.0 * exp(cumsum(rate_true) / fs);
x = x_clean .* exp(0.05 * randn(1, T));

%% Sliding fits
% Windows of 30 s (61 samples), causal (the window ends at the sample: usable in real time) and centered (the
% window surrounds the sample), and a shorter centered window of 10 s (21 samples). `rate` is in 1/s because `fs`
% is in Hz; `fit` is the value of the fitted exponential at each sample.
wlen_long = 61; % samples (30 s)
wlen_short = 21; % samples (10 s)
[rate_causal, fit_causal] = exponential_fit_sliding(x, wlen_long, fs, true);
[rate_centered, fit_centered] = exponential_fit_sliding(x, wlen_long, fs, false);
[rate_short, fit_short] = exponential_fit_sliding(x, wlen_short, fs, false);

fast = (t >= 20) & (t <= 40);
slow = (t >= 120) & (t <= 200);
tau_fast_est = -1 / mean(rate_centered(fast));
tau_slow_est = -1 / mean(rate_centered(slow));
fprintf('time constant of the fast phase: %.1f s (true %.0f s)\n', tau_fast_est, tau_fast);
fprintf('time constant of the slow phase: %.1f s (true %.0f s)\n', tau_slow_est, tau_slow);
fprintf('half-life of the slow phase: %.1f s\n', log(2) * tau_slow_est);
fprintf('scatter of the rate in the slow phase: 30 s window %.5f 1/s, 10 s window %.5f 1/s\n', ...
    std(rate_centered(slow), 1), std(rate_short(slow), 1));

%% The signal and its local exponential fit
% The noisy signal, the noise-free curve and the centered 30 s fit, on a logarithmic amplitude axis. What to look
% for: each phase is a straight line on this axis, and the slope changes at 60 s (dotted line); the fit follows
% the noise-free curve and is undefined (not drawn) over half a window at each end.
figure('Position', [100, 100, 1000, 400]);
semilogy(t, x, '.', 'Color', 0.6 * [1 1 1]);
hold on
semilogy(t, x_clean, 'k', 'LineWidth', 2);
semilogy(t, fit_centered, 'Color', [0.85 0.1 0.1]);
xline(t_change, 'k:');
xlabel('time (s)');
ylabel('amplitude (a.u., logarithmic)');
title('Two-phase exponential recovery and its sliding fit');
legend('noisy signal', 'noise-free signal', 'centered fit, 30 s window');
grid on

%% The rate with a causal and a centered window
% The true rate and the two estimates with the 30 s window. What to look for: both estimates take one window
% length (30 s) to go from the first rate to the second; the centered one crosses the midpoint at the time of the
% change (60 s), the causal one 15 s later, because its window looks back only.
figure('Position', [100, 100, 1000, 400]);
plot(t, rate_true, 'k', 'LineWidth', 2);
hold on
plot(t, rate_causal, 'Color', [0 0.45 0.74]);
plot(t, rate_centered, 'Color', [0.85 0.1 0.1]);
xline(t_change, 'k:');
xlabel('time (s)');
ylabel('rate (1/s)');
title('A causal window reports a change of rate late by half its length');
legend('true rate', 'causal window, 30 s', 'centered window, 30 s', 'Location', 'southeast');
grid on

%% The window length
% The centered estimates with the 30 s and the 10 s windows. What to look for: the short window follows the change
% of rate in 10 s instead of 30 s, at the price of a much larger scatter: the scatter of a slope fitted to white
% noise decreases as the window length to the power 3/2.
figure('Position', [100, 100, 1000, 400]);
plot(t, rate_short, 'Color', [0.93 0.55 0.1]);
hold on
plot(t, rate_centered, 'Color', [0.85 0.1 0.1]);
plot(t, rate_true, 'k', 'LineWidth', 2);
xline(t_change, 'k:');
xlabel('time (s)');
ylabel('rate (1/s)');
title('A shorter window reacts faster and is noisier');
legend('centered window, 10 s', 'centered window, 30 s', 'true rate', 'Location', 'southeast');
grid on
