% example_state_space_identify_em - Learning the mixing matrix and the sensor noise
%   of a linear state-space model from the data, with the
%   expectation-maximization of state_space_identify_em.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_state_space_identify_em.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Learning the mixing matrix and the sensor noise of a state-space model
% A Kalman smoother separates sources from noisy mixtures when the model is known: the dynamics of the sources,
% the matrix that mixes them onto the sensors, and the noise covariances. In practice the dynamics can often be
% presumed (a slow and a fast process, a resonance at a known frequency), but the mixing matrix and the noise level
% of each sensor cannot. `state_space_identify_em` estimates them by expectation-maximization (EM): it alternates a
% Kalman smoother with the current parameters and a closed-form update of the parameters from the smoothed states,
% and the likelihood of the data increases at every iteration.
%
% The model is $s_{k+1} = A s_k + w_k$, $x_k = H s_k + v_k$, with $A$ and the covariance $Q$ of $w$ known, and the
% observation matrix $H$ and the covariance $R$ of $v$ unknown.
%
% The example mixes two synthetic sources of different time scales onto four sensors of unequal noise, and starts
% the EM from a mixing matrix that is far from the true one.
%
% What to look for: the log-likelihood rises quickly and then flattens; the estimated mixing matrix and noise
% variances come close to the true ones; and the sources recovered with the estimated model are close to those
% recovered with the true model, which is the best that can be done.

clear
close all
clc

%% Two sources of known dynamics on four noisy sensors
% Synthetic data, 3000 samples at 100 Hz (arbitrary units, a.u.). The sources are first-order autoregressive
% processes of unit variance: a slow one (coefficient 0.98, time constant of about 0.5 s) and a fast one
% (coefficient 0.5, about 0.014 s). `H_true` mixes them onto four sensors, whose white noises have standard
% deviations from 0.3 to 1 a.u.: the last sensor is much noisier than the first.
fs = 100.0; % Hz
T = 3000;
t = (0 : T - 1) / fs; % s
a = [0.98, 0.5];
A = diag(a);
Q = diag(1 - a .^ 2); % process noise variances giving sources of unit variance
H_true = [1.0, 0.5
          0.8, -0.6
          -0.3, 1.0
          0.6, 0.9];
noise_sd_true = [0.3, 0.5, 0.7, 1.0]; % a.u.
w = sqrt(diag(Q)) .* randn(2, T);
v = noise_sd_true' .* randn(4, T);
s_true = zeros(2, T);
for k = 2 : T
    s_true(:, k) = A * s_true(:, k - 1) + w(:, k);
end
x = H_true * s_true + v;

%% Expectation-maximization
% The EM starts from a mixing matrix that only says that the first two sensors see mostly the first source and
% the last two mostly the second (this fixes the order and the signs of the sources, which the data alone cannot),
% and from equal noise variances equal to the variance of the data. The dynamics `A` and `Q` are given and kept.
% The first state has a zero mean and the stationary covariance of the sources (the identity).
H0 = [1 0; 1 0; 0 1; 0 1];
R0 = var(x(:), 1) * eye(4);
n_iter = 60;
tol = 1e-7;
[H, Q_out, R, s_em, loglik] = state_space_identify_em(x, A, H0, Q, R0, n_iter, false, tol, zeros(2, 1), eye(2));
noise_sd = sqrt(diag(R))';
fprintf('iterations done: %d\n', numel(loglik) - 1);
disp('true mixing matrix:'); disp(H_true);
disp('estimated mixing matrix:'); disp(round(H, 2));
fprintf('true sensor noise SD (a.u.):      %s\n', mat2str(noise_sd_true));
fprintf('estimated sensor noise SD (a.u.): %s\n', mat2str(round(noise_sd, 2)));

%% The likelihood never decreases
% The log-likelihood of the data with the parameters at the start of each iteration (the last point: the returned
% parameters), per sample. What to look for: a steep rise in the first iterations, where the mixing matrix is
% found, then a plateau: more iterations bring little.
figure('Position', [100, 100, 700, 350]);
plot(0 : numel(loglik) - 1, loglik / T, 'o-', 'MarkerSize', 3);
xlabel('EM iteration');
ylabel('log-likelihood per sample (nats)');
title('Log-likelihood of the observations during the EM');
grid on

%% Estimated against true parameters
% Left: the eight entries of the mixing matrix, estimated against true, with the starting values. Right: the noise
% standard deviation of each sensor. What to look for: the estimates are on the diagonal line, although the
% starting values were far from it; the noise levels of the four sensors, all equal at the start, are told apart.
figure('Position', [100, 100, 1000, 400]);
subplot(1, 2, 1);
plot([-1, 1.2], [-1, 1.2], 'k--', 'LineWidth', 1);
hold on
plot(H_true(:), H0(:), 's', 'Color', 0.5 * [1 1 1]);
plot(H_true(:), H(:), 'o', 'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1]);
xlabel('true entry of H (a.u.)');
ylabel('estimated entry of H (a.u.)');
title('Mixing matrix');
legend('equality', 'start', 'EM estimate', 'Location', 'northwest');
grid on
subplot(1, 2, 2);
hb = bar(1 : 4, [noise_sd_true', noise_sd']);
hb(1).FaceColor = 'k';
hb(2).FaceColor = [0.85 0.1 0.1];
hold on
yline(sqrt(R0(1, 1)), '--', 'Color', 0.5 * [1 1 1]);
xlabel('sensor');
ylabel('noise standard deviation (a.u.)');
title('Sensor noise');
legend('true', 'EM estimate', 'start', 'Location', 'northwest');
grid on

%% The recovered sources
% The states returned by the EM are the Kalman smoother estimates of the sources with the estimated model. They
% are compared with the estimates of the same smoother with the true model (`state_space_filter_ekf`, given the
% matrices), which no estimator can beat. What to look for: the two estimates of each source are almost the
% same curve, close to the true source; the fast source, which looks like the noise, is recovered with a larger
% error than the slow one.
[~, s_oracle] = state_space_filter_ekf(x, A, H_true, [], [], zeros(2, 1), eye(2), Q, diag(noise_sd_true .^ 2));
rmse_em = sqrt(mean((s_em - s_true) .^ 2, 2))';
rmse_oracle = sqrt(mean((s_oracle - s_true) .^ 2, 2))';
fprintf('source error with the estimated model (RMS, sources of unit variance): %s\n', mat2str(round(rmse_em, 3)));
fprintf('source error with the true model:                                      %s\n', mat2str(round(rmse_oracle, 3)));

win = t < 2.0;
names = {'slow source', 'fast source'};
figure('Position', [100, 100, 1000, 550]);
for i = 1 : 2
    subplot(2, 1, i);
    plot(t(win), s_true(i, win), 'k', 'LineWidth', 2);
    hold on
    plot(t(win), s_oracle(i, win), 'Color', [0 0.45 0.74]);
    plot(t(win), s_em(i, win), '--', 'Color', [0.85 0.1 0.1]);
    ylabel('amplitude (a.u.)');
    title(['The ', names{i}]);
    grid on
    if i == 1
        legend('true source', 'smoother, true model', 'smoother, model learned by EM', ...
            'Location', 'northeast', 'Orientation', 'horizontal');
    end
end
xlabel('time (s)');
