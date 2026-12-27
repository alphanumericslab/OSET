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

function test_results_do_not_depend_on_the_units(tc)
% observations and noise variances in other units: same iterations, no variance floor
rs = RandStream('mt19937ar', 'Seed', 41);
x = randn(rs, 1, 100); x = x - mean(x);
ref = {};
for u = [1 1e-10 1e10]
    out = cell(1, 5);
    [out{:}] = tc.verifyWarningFree(@() state_space_identify_em(u * x, 0.8, 1, u ^ 2, u ^ 2, 4, true, [], [], u ^ 2)); % every update is accepted
    tc.verifyNumElements(out{5}, 5); tc.verifyTrue(all(diff(out{5}) > 0));
    out = {out{1}, out{2} / u ^ 2, out{3} / u ^ 2, out{4} / u, diff(out{5})};
    if isempty(ref), ref = out; end
    for i = 1 : 5
        tc.verifyEqual(out{i}, ref{i}, 'RelTol', 1e-8, 'AbsTol', 1e-10);
    end
end
end

function test_small_process_noise_variance(tc)
% a slow state: Q is 1e-16 of the state power, below the resolution of the second moments of the state
rs = RandStream('mt19937ar', 'Seed', 3);
s = 0.9999 .^ (0 : 499) + 1e-8 * randn(rs, 1, 500);
[~, Q, ~, ~, ll] = state_space_identify_em([s; 0.5 * s] + randn(rs, 2, 500), 0.9999, [1; 0.5], 1e-15, 3 * eye(2), 30, true, 0, [], 1);
tc.verifyTrue(Q > 0 && Q < 2e-15 && all(diff(ll) > 0));
end

function test_dependent_channels_keep_the_last_accepted_parameters(tc)
% two copies of a channel: the likelihood has no maximum, and the updated covariance is singular
[~, x] = simulate(300, 0.7, 5);
x = x([1 1], :);
[Hh, Q, R, sh, ll] = tc.verifyWarning(@() state_space_identify_em(x, 0.9, [1; 1], 1, eye(2), 50), 'state_space_identify_em:loglik');
tc.verifyTrue(all(isfinite(ll)) && all(diff(ll) >= 0));
% the states are those of the returned parameters
[~, smooth] = state_space_filter_ekf(x, 0.9, Hh, [], [], 0, 1e4, Q, R);
tc.verifyEqual(sh, smooth, 'AbsTol', 1e-8);
end

function test_zero_q0_needs_p0(tc)
[~, x] = simulate(50, 0.7, 7);
x = x(1, :);
tc.verifyError(@() state_space_identify_em(x, 0.9, 1, 0, 1), 'state_space_identify_em:P0');
[~, Q, ~, sh, ll] = tc.verifyWarning(@() state_space_identify_em(x, 0.9, 1, 0, 1, 5, false, [], [], 1), 'state_space_identify_em:zeroQ');
tc.verifyEqual(Q, 0); tc.verifyTrue(all(diff(ll) >= 0));
tc.verifyEqual(sh(2 : end), 0.9 * sh(1 : end - 1), 'AbsTol', 1e-10); % deterministic states
% exact measurements of more channels than states
ws = warning('off', 'state_space_identify_em:zeroR'); restore = onCleanup(@() warning(ws));
tc.verifyError(@() state_space_identify_em([x; 2 * x], 0.9, [1; 2], 1, zeros(2)), 'state_space_identify_em:R0');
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
