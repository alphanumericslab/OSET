function tests = test_state_space_filter_ekf
% Unit tests of state_space_filter_ekf (mirroring python/tests/unit/test_state_space_filter_ekf.py): the linear
% filter is the recursive mean of a constant and the smoother the batch least-squares solution of a random walk; a
% nonlinear frequency tracker with a gap; missing channels; inputs; adaptation of R; state bounds; matrices and
% functions give the same results; orientation and input validation.
tests = functiontests(localfunctions);
end

function [y, step, m] = tracker()
% Sinusoid of slowly varying frequency in noise, with a gap; the states are the phase and its step
rs = RandStream('mt19937ar', 'Seed', 3);
n = 2000;
step = 0.1 + 0.02 * sin((0 : n - 1) / 300);
y = cos(cumsum(step)) + 0.2 * randn(rs, 1, n);
y(1001 : 1010) = NaN;
F = [1 1; 0 1];
m.f = @(X, u, k) F * X;
m.h = @(X, u, k) cos(X(1));
m.jac_f = @(X, u, k) deal(F, eye(2));
m.jac_h = @(X, u, k) deal([-sin(X(1)), 0], 1);
m.X0 = [0; 0.11]; m.P0 = diag([0.1, 1e-3]); m.Q = diag([1e-6, 1e-7]); m.R = 0.04;
end

function test_constant_state_is_the_recursive_mean(tc)
y = [2 4 3 7 -1 5];
[Xhat, Xsmooth, Phat, Psmooth, innov] = tc.verifyWarning(@() state_space_filter_ekf(y, 1, 1, [], [], 0, 1e12, 0, 2), ...
    'state_space_filter_ekf:zeroQ');
n = 1 : 6;
tc.verifySize(Xhat, [1 6]); tc.verifySize(Phat, [1 1 6]); tc.verifySize(innov, [1 6]);
tc.verifyEqual(Xhat, cumsum(y) ./ n, 'RelTol', 1e-9);
tc.verifyEqual(squeeze(Phat)', 2 ./ n, 'RelTol', 1e-9);
% without process noise the smoother gives the final estimate at every sample
tc.verifyEqual(Xsmooth, mean(y) * ones(1, 6), 'RelTol', 1e-9);
tc.verifyEqual(squeeze(Psmooth)', 2 / 6 * ones(1, 6), 'RelTol', 1e-9);
tc.verifyEqual(innov(1), 2);
end

function test_smoother_is_the_batch_least_squares_solution(tc)
rs = RandStream('mt19937ar', 'Seed', 0);
n = 60; q = 0.3; r = 0.5; x0 = 1; p0 = 4;
y = cumsum(randn(rs, 1, n)) + randn(rs, 1, n);
y([8 9 31]) = NaN;
[~, Xsmooth, ~, Psmooth, innov] = state_space_filter_ekf(y, 1, 1, [], [], x0, p0, q, r);
% normal equations of sum (y - x)^2 / r + sum (x(k+1) - x(k))^2 / q + (x(1) - x0)^2 / p0
obs = isfinite(y);
Dm = diff(eye(n));
J = diag(obs / r) + Dm' * Dm / q;
J(1, 1) = J(1, 1) + 1 / p0;
b = y(:) / r; b(~obs) = 0;
b(1) = b(1) + x0 / p0;
tc.verifyEqual(Xsmooth, (J \ b)', 'AbsTol', 1e-9);
tc.verifyEqual(squeeze(Psmooth)', diag(inv(J))', 'AbsTol', 1e-9);
tc.verifyEqual(isnan(innov), ~obs);
end

function test_nonlinear_frequency_tracking_with_a_gap(tc)
[y, step, m] = tracker();
[Xhat, Xsmooth, Phat, Psmooth, innov] = state_space_filter_ekf(y, m.f, m.h, m.jac_f, m.jac_h, m.X0, m.P0, m.Q, m.R);
mid = 201 : 1800;
err_f = sqrt(mean((Xhat(2, mid) - step(mid)).^2));
err_s = sqrt(mean((Xsmooth(2, mid) - step(mid)).^2));
tc.verifyLessThan(err_s, err_f); tc.verifyLessThan(err_f, 0.01); % the phase step is 0.08 to 0.12 rad per sample
tc.verifyTrue(all(isnan(innov(1001 : 1010))) && all(isfinite(innov(1 : 1000))));
tc.verifyTrue(all(isfinite(Xsmooth(:))));
tc.verifyTrue(all(Psmooth(2, 2, :) <= Phat(2, 2, :) + 1e-12)); % all the samples never know less than the past ones
% the covariance grows over the gap, where the state is only predicted
tc.verifyGreaterThan(Phat(1, 1, 1010), Phat(1, 1, 1000));
end

function test_r_adaptation(tc)
[y, step, m] = tracker();
m.R = 0.4; % ten times the noise variance
fixed = state_space_filter_ekf(y, m.f, m.h, m.jac_f, m.jac_h, m.X0, m.P0, m.Q, m.R);
adapted = state_space_filter_ekf(y, m.f, m.h, m.jac_f, m.jac_h, m.X0, m.P0, m.Q, m.R, [], [], 0.95, 21);
late = 401 : 1800;
rmse = @(v) sqrt(mean((v(2, late) - step(late)).^2));
tc.verifyLessThan(rmse(adapted), rmse(fixed)); tc.verifyLessThan(rmse(adapted), 0.01);
% a scalar R of two channels becomes a matrix when adapted
rs = RandStream('mt19937ar', 'Seed', 7);
truth = cumsum(0.1 * randn(rs, 1, 500));
y2 = truth + [0.3; 0.6] .* randn(rs, 2, 500);
Xhat = state_space_filter_ekf(y2, 1, [1; 1], [], [], 0, 1, 0.01, 1, [], [], 0.9, 20);
tc.verifyLessThan(sqrt(mean((Xhat(101 : end) - truth(101 : end)).^2)), 0.25);
end

function test_r_adaptation_with_a_changing_noise_gain(tc)
% the state is not observed by the first two samples; the same noise (1, 1) with the first gain 1 or 10
for gain = [1 10]
    Xhat = state_space_filter_ekf([gain 1 1], 1, @(X, u, k) (k == 3) * X, [], ...
        @(X, u, k) deal(double(k == 3), 1 + (gain - 1) * (k == 1)), 0, 0.5, 0.25, 1, [], [], 0.5, 2);
    % third sample: prior variance 1 and adapted R = 1
    tc.verifyEqual(Xhat(3), 0.5, 'AbsTol', 1e-12);
end
% two sensors of changing gains, with an incomplete sample: the filter of the observations divided by the gains
rs = RandStream('mt19937ar', 'Seed', 8);
n = 200;
gains = [1 + 0.9 * sin((0 : n - 1) / 9); exp(cos((0 : n - 1) / 17))];
z = cumsum(0.1 * randn(rs, 1, n)) ./ gains + [0.3; 0.6] .* randn(rs, 2, n);
z(2, 51) = NaN;
a = cell(1, 5); b = cell(1, 5);
[a{:}] = state_space_filter_ekf(gains .* z, 1, @(X, u, k) [1; 1] * X, [], ...
    @(X, u, k) deal([1; 1], diag(gains(:, k))), 0, 1, 0.01, eye(2), [], [], 0.9, 20);
[b{:}] = state_space_filter_ekf(z, 1, @(X, u, k) X ./ gains(:, k), [], ...
    @(X, u, k) deal(1 ./ gains(:, k), eye(2)), 0, 1, 0.01, eye(2), [], [], 0.9, 20);
for i = 1 : 4
    tc.verifyEqual(a{i}, b{i}, 'AbsTol', 1e-10);
end
tc.verifyEqual(a{5}, gains .* b{5}, 'AbsTol', 1e-10);
end

function test_zero_q_corrects_the_initial_uncertainty(tc)
% prior 0 of variance 1, measurement 2 of variance 1: the estimate is their mean
[Xhat, ~, Phat] = tc.verifyWarning(@() state_space_filter_ekf([2 NaN], 1, 1, [], [], 0, 1, 0, 1), 'state_space_filter_ekf:zeroQ');
tc.verifyEqual(Xhat, [1 1], 'AbsTol', 1e-12); tc.verifyEqual(Phat(1), 0.5, 'AbsTol', 1e-12);
end

function test_missing_channel_is_left_out(tc)
rs = RandStream('mt19937ar', 'Seed', 1);
truth = cumsum(0.1 * randn(rs, 1, 300));
y = [truth + 0.3 * randn(rs, 1, 300); truth + 0.3 * randn(rs, 1, 300)];
C = [1; 1];
[a1, a2, ~, a4, a5] = state_space_filter_ekf(y(1, :), 1, 1, [], [], 0, 10, 0.01, 0.09);
y_nan = y; y_nan(2, :) = NaN;
[b1, b2, ~, b4, b5] = state_space_filter_ekf(y_nan, 1, C, [], [], 0, 10, 0.01, 0.09);
tc.verifyEqual(b1, a1, 'AbsTol', 1e-12); tc.verifyEqual(b2, a2, 'AbsTol', 1e-12); tc.verifyEqual(b4, a4, 'AbsTol', 1e-12);
tc.verifyTrue(all(isnan(b5(2, :)))); tc.verifyEqual(b5(1, :), a5, 'AbsTol', 1e-12);
% two channels halve the variance of the estimate
[~, c2] = state_space_filter_ekf(y, 1, C, [], [], 0, 10, 0.01, 0.09);
tc.verifyLessThan(mean((c2 - truth).^2), mean((a2 - truth).^2));
end

function test_matrices_and_functions_agree(tc)
rs = RandStream('mt19937ar', 'Seed', 2);
A = [0.9 0.2; -0.1 0.8];
C = [1 0.5; 0 1; 1 -1];
y = randn(rs, 3, 80);
Q = [0.2 0.05; 0.05 0.1];
R = diag([0.5 0.4 0.3]);
a = cell(1, 5); b = cell(1, 5);
[a{:}] = state_space_filter_ekf(y, A, C, [], [], [0 0], 2, Q, R, [], 0.98);
[b{:}] = state_space_filter_ekf(y, @(X, u, k) A * X, @(X, u, k) C * X, @(X, u, k) deal(A, eye(2)), ...
    @(X, u, k) deal(C, eye(3)), [0; 0], 2 * eye(2), Q, R, [], 0.98);
for i = 1 : 5
    tc.verifyEqual(b{i}, a{i}, 'AbsTol', 1e-12);
end
% noise Jacobians: w = L w' with cov(w') = I gives the same filter as Q = L L'
L = chol(Q, 'lower');
[~, c2] = state_space_filter_ekf(y, @(X, u, k) A * X, C, @(X, u, k) deal(A, L), [], [0 0], 2, 1, R, [], 0.98);
tc.verifyEqual(c2, a{2}, 'AbsTol', 1e-10);
end

function test_inputs_and_sample_index(tc)
u = 0 : 9;
y = nan(1, 10); % prediction only
f = @(X, uk, k) X + uk + 0 * k;
jac = @(X, uk, k) deal(1, 1);
[Xhat, Xsmooth, ~, ~, innov] = state_space_filter_ekf(y, f, 1, jac, [], 0, 1, 0.1, 1, u);
tc.verifyEqual(Xhat, [0, cumsum(u(1 : end - 1))], 'AbsTol', 1e-12);
tc.verifyTrue(all(isnan(innov)));
tc.verifyEqual(Xsmooth, Xhat, 'AbsTol', 1e-12);
tc.verifyEqual(state_space_filter_ekf(y, f, 1, jac, [], 0, 1, 0.1, 1, u'), Xhat, 'AbsTol', 1e-12);
% the functions receive the 1-based sample index
[Xk] = state_space_filter_ekf(y, @(X, uk, k) k, 1, jac, [], 0, 1, 0.1, 1);
tc.verifyEqual(Xk, [0, 1 : 9]);
end

function test_state_bounds_and_orientation(tc)
rs = RandStream('mt19937ar', 'Seed', 5);
y = 0.2 + 0.5 * randn(rs, 1, 200);
[f1, f2] = state_space_filter_ekf(y, 1, 1, [], [], 0.2, 1, 0.01, 0.25);
[b1, b2] = state_space_filter_ekf(y, 1, 1, [], [], 0.2, 1, 0.01, 0.25, [], [], [], [], [0 Inf]);
tc.verifyLessThan(min(f1), 0); tc.verifyGreaterThanOrEqual(min(b1), 0); tc.verifyGreaterThanOrEqual(min(b2), 0);
[c1, c2] = state_space_filter_ekf(y', 1, 1, [], [], 0.2, 1, 0.01, 0.25);
tc.verifyEqual(c1, f1); tc.verifyEqual(c2, f2);
end

function test_zero_r_warns_and_default_is_silent(tc)
y = 0 : 4;
Xhat = tc.verifyWarning(@() state_space_filter_ekf(y, 1, 1, [], [], 0, 1, 1, 0), 'state_space_filter_ekf:zeroR');
tc.verifyEqual(Xhat, y, 'AbsTol', 1e-12); % the measurements are taken as exact
tc.verifyWarningFree(@() state_space_filter_ekf(y, 1, 1, [], [], 0, 1, 1, 1));
end

function test_bad_input(tc)
y = zeros(2, 10);
C = [1; 1];
fn = 'state_space_filter_ekf';
state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], [], 1, 1, 1), [fn ':X0']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, eye(2), 1, 1), [fn ':P0']);
tc.verifyError(@() state_space_filter_ekf(y, eye(2), C, [], [], 0, 1, 1, 1), [fn ':model']);
tc.verifyError(@() state_space_filter_ekf(y, 1, ones(3, 1), [], [], 0, 1, 1, 1), [fn ':model']);
tc.verifyError(@() state_space_filter_ekf(y, @(X, u, k) X, C, [], [], 0, 1, 1, 1), [fn ':model']);
tc.verifyError(@() state_space_filter_ekf(y, 1, @(X, u, k) C * X, [], [], 0, 1, 1, 1), [fn ':model']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, ones(2, 3), 1), [fn ':noise']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, eye(2), 1), [fn ':noise']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, eye(3)), [fn ':noise']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, zeros(1, 7)), [fn ':u']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 0), [fn ':alpha']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 1.5), [fn ':alpha']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 1, 0), [fn ':gamma']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 1, 0.9), [fn ':r_adapt_wlen']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 1, 0.9, 2.5), [fn ':r_adapt_wlen']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 1, 1, [], [1 0]), [fn ':state_bounds']);
tc.verifyError(@() state_space_filter_ekf(y, 1, C, [], [], 0, 1, 1, 1, [], 1, 1, [], [0 1 2]), [fn ':state_bounds']);
end
