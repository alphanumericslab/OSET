function tests = test_sobi
% Unit tests of sobi (the OSET entry point of the SOBI implementation kept in third_party/sobi/oset-port; mirroring
% python/tests/unit/test_sobi.py): separation of autoregressive sources, Gaussian sources that a single lag (amuse)
% cannot separate, the order and signs of the components, exactly diagonal lagged covariances for two channels, the
% iteration controls, and input validation.
tests = functiontests(localfunctions);
end

function v = isr_db(G)
% Worst interference-to-signal ratio of a global matrix W A, over the outputs (dB)
G2 = sort(G .^ 2, 2);
v = 10 * log10(max(sum(G2(:, 1 : end - 1), 2) ./ G2(:, end)));
end

function [s, A0] = ar_sources(coefs, n, seed)
rs = RandStream('mt19937ar', 'Seed', seed);
s = zeros(numel(coefs), n);
for i = 1 : numel(coefs)
    s(i, :) = filter(1, [1, -coefs(i)], randn(rs, 1, n));
end
A0 = randn(rs, numel(coefs));
end

function test_separates_ar_sources(tc)
[s, A0] = ar_sources([0.95, 0.5, -0.6], 20000, 0);
x = A0 * s;
[y, W, A] = sobi(x + 10); % the channel means are removed
tc.verifySize(y, size(s)); tc.verifySize(W, [3 3]);
tc.verifyLessThan(isr_db(W * A0), -20);
tc.verifyEqual(cov(y'), eye(3), 'AbsTol', 1e-2);
tc.verifyEqual(A * W, eye(3), 'AbsTol', 1e-10);
tc.verifyEqual(y, W * (x - mean(x, 2)), 'AbsTol', 1e-9);
% slowest component first: the sources in the order of their AR coefficients 0.95, 0.5, -0.6
[~, src] = max(abs(W * A0), [], 2);
tc.verifyEqual(src', 1 : 3);
lag1 = mean(y(:, 2 : end) .* y(:, 1 : end - 1), 2);
tc.verifyTrue(lag1(1) > lag1(2) && lag1(2) > lag1(3));
% deterministic signs: the entry of largest magnitude of each row of W is positive
[~, col] = max(abs(W), [], 2);
tc.verifyTrue(all(W(sub2ind([3 3], (1 : 3)', col)) > 0));
end

function test_several_lags_separate_what_one_lag_cannot(tc)
% two Gaussian sources with the same autocorrelation at lag 1 (0.5) and different ones at lag 2:
% an AR(1) process (0.25 at lag 2) and an MA(1) process (0 at lag 2)
rs = RandStream('mt19937ar', 'Seed', 3);
e = randn(rs, 2, 100001);
s1 = filter(1, [1, -0.5], e(1, :));
s = [s1(2 : end); e(2, 2 : end) + e(2, 1 : end - 1)];
A0 = [1, 0.6; -0.4, 1];
x = A0 * s;
[~, W] = sobi(x, 5);
tc.verifyLessThan(isr_db(W * A0), -20);
[~, Wa] = amuse(x, 1);
tc.verifyLessThan(isr_db(W * A0), isr_db(Wa * A0) - 10); % a single lag cannot tell them apart
% with n_lags = 1, sobi is amuse at lag 1 (same components up to their sign), when the lag-1 values differ
[s2, B0] = ar_sources([0.9, -0.3], 5000, 1);
x2 = B0 * s2; x2 = x2 - mean(x2, 2);
c = corrcoef([sobi(x2, 1); amuse(x2, 1)]');
tc.verifyEqual(abs(c(1 : 2, 3 : 4)), eye(2), 'AbsTol', 1e-6);
end

function test_two_channels_are_exactly_diagonalized_at_one_lag(tc)
[s, A0] = ar_sources([0.9, -0.3], 5000, 1);
y = sobi(A0 * s, 1);
c = y(:, 2 : end) * y(:, 1 : end - 1)' / (size(y, 2) - 1);
tc.verifyLessThan(abs(c(1, 2) + c(2, 1)), 1e-9); % the symmetrized lagged covariance is diagonal
end

function test_iteration_controls(tc)
[s, A0] = ar_sources([0.95, 0.5, -0.6], 5000, 0);
x = A0 * s;
[~, full] = sobi(x);
[~, one] = sobi(x, [], 1);
tc.verifyGreaterThan(max(abs(one(:) - full(:))), 1e-6); % one sweep is not converged
[~, fine] = sobi(x, 10, 100, 1e-12);
tc.verifyEqual(fine, full, 'AbsTol', 1e-6);
end

function test_package_is_on_the_path(tc)
tc.verifyNotEmpty(which('oset_sobi.sobi'));
end

function test_bad_input(tc)
[s, A0] = ar_sources([0.9, -0.3], 200, 0);
x = A0 * s;
for n_lags = [0, 200, 2.5]
    tc.verifyError(@() sobi(x, n_lags), 'sobi:n_lags');
end
tc.verifyError(@() sobi(x, 5, 0), 'sobi:max_sweeps');
tc.verifyError(@() sobi([x; x(1, :) + x(2, :)]), 'sobi:rank');
tc.verifyError(@() sobi(x(:, 1)), 'sobi:input');
end
