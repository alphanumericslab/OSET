function tests = test_state_space_identify_em
% Unit tests of state_space_identify_em (mirroring python/tests/unit/test_state_space_identify_em.py): the
% likelihood never decreases and ends above that of the true parameters, the mixing matrix and the noise covariance
% are recovered, the returned states are the Kalman smoother of the returned parameters, the estimation of Q, the
% stopping rule, a single channel, warnings and input validation.
tests = functiontests(localfunctions);
end

function [s, x, H0, A, H] = simulate(n, noise_sd, seed)
A = diag([0.95, 0.3]);
H = [1 0.5; 0.3 1; -0.7 0.8; 0.5 -0.6];
rs = RandStream('mt19937ar', 'Seed', seed);
s = zeros(2, n);
for k = 2 : n
    s(:, k) = A * s(:, k - 1) + randn(rs, 2, 1);
end
x = H * s + noise_sd * randn(rs, 4, n);
H0 = H + 0.3 * randn(rs, 4, 2);
end

function test_likelihood_increases_and_parameters_are_recovered(tc)
[s, x, H0, A, H] = simulate(800, 0.7, 2);
[Hh, Q, R, sh, ll] = state_space_identify_em(x, A, H0, eye(2), eye(4), 100);
tc.verifySize(Hh, [4 2]); tc.verifySize(R, [4 4]); tc.verifySize(sh, [2 800]); tc.verifySize(ll, [1 101]);
tc.verifyEqual(Q, eye(2)); % not estimated
tc.verifyTrue(all(diff(ll) > -1e-6 * abs(ll(1)))); % EM never decreases the likelihood
% the maximum of the likelihood is at least the likelihood of the true parameters
[~, ~, ~, ~, ll_true] = state_space_identify_em(x, A, H, eye(2), 0.49 * eye(4), 1);
tc.verifyGreaterThan(ll(end), ll_true(1)); tc.verifyGreaterThan(ll_true(1), ll(1));
tc.verifyLessThan(norm(Hh - H, 'fro'), 0.3 * norm(H0 - H, 'fro'));
tc.verifyEqual(diag(R), 0.49 * ones(4, 1), 'AbsTol', 0.2); tc.verifyEqual(R, R');
% the smoothed states follow the true ones
c = corrcoef(sh(1, :), s(1, :));
tc.verifyGreaterThan(c(1, 2), 0.95);
end

function test_states_are_the_smoother_of_the_returned_parameters(tc)
[~, x, H0, A] = simulate(300, 0.7, 5);
cases = {3, 0; 100, 1e-4};
for i = 1 : 2
    [Hh, Q, R, sh, ll] = state_space_identify_em(x, A, H0, eye(2), eye(4), cases{i, 1}, false, cases{i, 2}, [0.5 -0.5], 2);
    [~, ref] = state_space_filter_ekf(x, A, Hh, [], [], [0.5 -0.5], 2, Q, R);
    tc.verifyEqual(sh, ref, 'AbsTol', 1e-8);
end
tc.verifyLessThan(numel(ll), 101); % stopped by the tolerance
end

function test_estimate_q(tc)
[~, x, ~, A, H] = simulate(800, 0.7, 4);
[Hh, Q, ~, ~, ll] = state_space_identify_em(x, A, H, 4 * eye(2), 0.49 * eye(4), 30, true);
tc.verifyTrue(all(diff(ll) > -1e-6 * abs(ll(1))));
tc.verifyEqual(Q, diag(diag(Q))); tc.verifyTrue(all(diag(Q) > 0));
% the product H Q H' (the observable part) moves toward the truth H I H'
start = norm(H * (4 * eye(2)) * H' - H * H', 'fro');
tc.verifyLessThan(norm(Hh * Q * Hh' - H * H', 'fro'), 0.5 * start);
end

function test_single_channel_and_orientation(tc)
rs = RandStream('mt19937ar', 'Seed', 6);
s = zeros(1, 800);
for k = 2 : 800
    s(k) = 0.9 * s(k - 1) + randn(rs);
end
x = 2 * s + 0.5 * randn(rs, 1, 800);
first = [];
for v = {x, x'}
    [Hh, ~, R, sh, ll] = state_space_identify_em(v{1}, 0.9, 1, 1, 1, 40);
    tc.verifySize(Hh, [1 1]); tc.verifySize(R, [1 1]); tc.verifySize(sh, [1 800]);
    % from H0 = 1 toward the true gain 2 (H and R trade off slowly in one channel)
    tc.verifyTrue(Hh > 1.5 && Hh < 2.3 && R > 0.1 && R < 1 && all(diff(ll) > 0));
    if isempty(first), first = Hh; end
    tc.verifyEqual(Hh, first);
end
end

function test_warnings_and_bad_input(tc)
[~, x, H0, A] = simulate(50, 0.7, 7);
fn = 'state_space_identify_em';
tc.verifyWarning(@() state_space_identify_em(x, A, H0, zeros(2), eye(4), 1, false, 1e-7, [], 1), [fn ':zeroQ']);
x_nan = x; x_nan(1, 4) = NaN;
tc.verifyError(@() state_space_identify_em(x, ones(2, 3), H0, eye(2), eye(4)), [fn ':size']);
tc.verifyError(@() state_space_identify_em(x, A, H0(1 : 3, :), eye(2), eye(4)), [fn ':size']);
tc.verifyError(@() state_space_identify_em(x, A, H0, eye(3), eye(4)), [fn ':size']);
tc.verifyError(@() state_space_identify_em(x, A, H0, eye(2), eye(3)), [fn ':size']);
tc.verifyError(@() state_space_identify_em(x_nan, A, H0, eye(2), eye(4)), [fn ':x']);
tc.verifyError(@() state_space_identify_em(x, A, H0, eye(2), eye(4), 0), [fn ':n_iter']);
tc.verifyError(@() state_space_identify_em(x, A, H0, eye(2), eye(4), 2.5), [fn ':n_iter']);
tc.verifyError(@() state_space_identify_em(x, A, H0, eye(2), eye(4), 5, false, 1e-7, [0 0 0]), [fn ':size']);
tc.verifyError(@() state_space_identify_em(x, A, H0, eye(2), eye(4), 5, false, 1e-7, [], eye(3)), [fn ':size']);
end
