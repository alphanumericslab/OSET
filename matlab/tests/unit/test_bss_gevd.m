function tests = test_bss_gevd
% test_bss_gevd - unit tests of the shared generalized eigenvalue decomposition gevd_spd and of its
%   users (matlab_issues item 132): pica mode 2 with an indefinite lagged covariance, the legacy
%   option of pica, nsca and sca_*, the aliases with the long names, the deprecated PiCA and NSCA,
%   and amuse. Same tests in python/tests/unit/test_bss_gevd.py.
tests = functiontests(localfunctions);
end

function [x, p1, p2, s] = mixture()
% 4-channel mixture of two pulse trains and two chirps (as make_inputs.m of the parity inputs)
n = 4000; p1 = zeros(1, n); p2 = p1; p1(50 : 200 : n) = 1; p2(30 : 137 : n) = 1; t = 0 : n - 1;
s = [conv(p1, hanning(31)', 'same'); conv(p2, hanning(21)', 'same'); sin(0.37*t.^1.1); cos(0.11*t.^1.2)];
x = [1 0.5 -0.3 0.2; 0.4 1 0.6 -0.5; -0.2 0.3 1 0.7; 0.6 -0.4 0.2 1] * s;
end

function test_gevd_spd_positive_definite_is_unchanged(tc)
rng(4); x = randn(4, 500); M1 = x(:, 2 : end) * x(:, 1 : end - 1)'; M1 = (M1 + M1') / 2; M2 = x * x';
[W, lambda, reg] = gevd_spd(M1, M2);
[V, D] = eig(M1, M2, 'chol'); [l, I] = sort(diag(D), 'descend');
tc.verifyFalse(reg);
tc.verifyEqual(W, V(:, I)'); % bitwise: the matrix is not touched
tc.verifyEqual(lambda, l);
Ws = gevd_spd(M1, M2, true);
[~, imax] = max(abs(Ws), [], 2);
tc.verifyTrue(all(Ws(sub2ind(size(Ws), (1 : 4)', imax)) > 0));
end

function test_gevd_spd_floor_and_errors(tc)
M1 = diag([1 2 3]); M2 = diag([1 -0.5 1e-12]);
[W, lambda, reg] = gevd_spd(M1, M2);
tc.verifyTrue(reg);
tc.verifyTrue(isreal(lambda) && all(diff(lambda) <= 0));
floor_ = sqrt(eps) * 1; % default relative floor times the largest eigenvalue
tc.verifyEqual(sort(lambda, 'descend'), sort([1; 2/floor_; 3/floor_], 'descend'), 'RelTol', 1e-12);
tc.verifyEqual(W * diag([1 floor_ floor_]) * W', eye(3), 'AbsTol', 1e-9);
[~, ~, reg] = gevd_spd(M1, M2, false, 1e-15); % a smaller floor still regularizes the negative eigenvalue
tc.verifyTrue(reg);
tc.verifyError(@() gevd_spd(M1, M2, false, 2), 'gevd_spd:rel_floor');
tc.verifyError(@() gevd_spd(M1, -eye(3)), 'gevd_spd:denominator');
end

function test_pica_mode_2_default(tc)
% the default mode 2: real eigenvalues in descending order, real unit-variance components
[x, p1, p2] = mixture();
[y, W, A] = pica(x, p1, p2, 2);
% matrices averaged over the reference samples of each rhythm (matlab_issues item 212)
[T0, T1] = synchronous_phase_samples(p1); A1 = x(:, T0) * x(:, T1)'; B = x(:, T0) * x(:, T0)';
A1 = (A1 + A1') / 2 / numel(T0); B = B / numel(T0);
[T0, T1] = synchronous_phase_samples(p2); A2 = x(:, T0) * x(:, T1)';
[Wg, lambda, reg] = gevd_spd(A1, (A2 + A2') / 2 / numel(T0), true);
tc.verifyTrue(reg); % the lagged covariance of peaks2 is indefinite
tc.verifyTrue(isreal(lambda) && all(diff(lambda) <= 0));
tc.verifyTrue(isreal(y) && isreal(W) && all(isfinite(y(:))));
tc.verifyEqual(sum((W * ((B + B') / 2)) .* W, 2), ones(4, 1), 'RelTol', 1e-10); % unit variance
tc.verifyEqual(W, Wg ./ sqrt(sum((Wg * ((B + B') / 2)) .* Wg, 2)), 'RelTol', 1e-12); % rows of gevd_spd, rescaled
tc.verifyEqual(y, W * x);
tc.verifyEqual(W * A, eye(4), 'AbsTol', 1e-8);
end

function test_legacy_modes_identical_on_full_rank_data(tc)
% legacy = true reproduces the default results whenever the second matrix is positive definite;
% pica mode 0 up to the scale sqrt(NN1) of the sums (matlab_issues item 212)
[x, p1, p2] = mixture();
nn1 = numel(synchronous_phase_samples(p1));
new = {call3(@() pica(x, p1)), call3(@() pica(x, p1, p2, 0))};
old = {call3(@() pica(x, p1, [], [], true)), call3(@() pica(x, p1, p2, 0, true))};
for k = 1 : 2
    tc.verifyEqual(new{k}{2}, old{k}{2} * sqrt(nn1), 'RelTol', 1e-9, 'AbsTol', 1e-12);
    tc.verifyEqual(new{k}{1}, old{k}{1} * sqrt(nn1), 'RelTol', 1e-9, 'AbsTol', 1e-9);
    tc.verifyEqual(new{k}{3}, old{k}{3} / sqrt(nn1), 'RelTol', 1e-9, 'AbsTol', 1e-12);
end
[o1{1 : 6}] = nsca(x, 1001 : 2000, 1 : 4000); [o2{1 : 6}] = nsca(x, 1001 : 2000, 1 : 4000, [], true);
tc.verifyEqual(o1, o2);
tc.verifyEqual(call3(@() sca_dft(x, 0.01, 0.05)), call3(@() sca_dft(x, 0.01, 0.05, true)));
tc.verifyEqual(call3(@() sca_bp(x, 0.01, 0.05)), call3(@() sca_bp(x, 0.01, 0.05, [], true)));
tc.verifyEqual(call3(@() sca_ma(x, 0.03, 0.02, 2)), call3(@() sca_ma(x, 0.03, 0.02, 2, true)));
tc.verifyError(@() pica(x, p1, p2, 3), 'pica:mode');
tc.verifyError(@() pica(x, p1, [], 2), 'pica:peaks2');
tc.verifyError(@() pica(x, p1, p2, 1, 'yes'), 'pica:legacy');
end

function test_aliases_equal_main_functions(tc)
[x, p1, p2] = mixture();
tc.verifyEqual(call3(@() periodic_component_analysis(x, p1, p2, 2)), call3(@() pica(x, p1, p2, 2)));
tc.verifyEqual(call3(@() periodic_component_analysis(x, p1, p2, 2, true)), call3(@() pica(x, p1, p2, 2, true)));
[o1{1 : 6}] = nonstationary_component_analysis(x, 1001 : 2000, 1 : 4000, 'CORR');
[o2{1 : 6}] = nsca(x, 1001 : 2000, 1 : 4000, 'CORR');
tc.verifyEqual(o1, o2);
tc.verifyEqual(call3(@() spectral_component_analysis_dft(x, 0.01, 0.05)), call3(@() sca_dft(x, 0.01, 0.05)));
tc.verifyEqual(call3(@() spectral_component_analysis_bp(x, 0.01, 0.05)), call3(@() sca_bp(x, 0.01, 0.05)));
tc.verifyEqual(call3(@() spectral_component_analysis_ma(x, 0.03, 0.02, 2)), call3(@() sca_ma(x, 0.03, 0.02, 2)));
end

function test_deprecated_pica_nsca_run_legacy(tc)
[x, p1, p2] = mixture();
tc.verifyWarning(@() PiCA(x, p1, p2, 2), 'OSET:PiCA:deprecated');
w = warning('off', 'OSET:PiCA:deprecated'); c = onCleanup(@() warning(w));
tc.verifyEqual(call3(@() PiCA(x, p1, p2, 2)), call3(@() pica(x, p1, p2, 2, true)));
tc.verifyEqual(call3(@() PiCA(x, p1)), call3(@() pica(x, p1, [], [], true)));
tc.verifyWarning(@() NSCA(x, 1001 : 2000, 1 : 4000), 'OSET:NSCA:deprecated');
w2 = warning('off', 'OSET:NSCA:deprecated'); c2 = onCleanup(@() warning(w2));
[o1{1 : 5}] = NSCA(x, 1001 : 2000, 1 : 4000); [o2{1 : 5}] = nsca(x, 1001 : 2000, 1 : 4000, [], true);
tc.verifyEqual(o1, o2);
end

function test_linearly_dependent_channels_run(tc)
% not a supported use case (the components in the common null space are undefined); only checks
% that the functions run
rng(5); x = randn(3) * randn(3, 1000); x = [x; x(2, :)];
y = nsca(x, 601 : 800, 1 : 1000);
tc.verifyTrue(all(isfinite(y(:))));
y = sca_dft(x, 0.04, 0.06);
tc.verifyTrue(all(isfinite(y(:))));
end

function test_amuse_separates_sources_with_distinct_autocorrelations(tc)
rng(6); T = 6000; t = 0 : T - 1;
s = [sin(2*pi*0.011*t); filter(1, [1 -0.8], randn(1, T)); randn(1, T)];
s = s - mean(s, 2);
x = [1 0.7 -0.4; -0.5 1 0.6; 0.3 -0.6 1] * s;
[y, W, A, lambda] = amuse(x, 4);
tc.verifyTrue(all(diff(lambda) <= 0));
tc.verifyEqual(W * A, eye(3), 'AbsTol', 1e-9);
tc.verifyEqual(y, W * x);
G = abs(corrcoef([y; s]')); G = G(1 : 3, 4 : 6); % |correlation| of components (rows) and sources
tc.verifyGreaterThan(min(max(G, [], 2)), 0.99); % each component matches one source
tc.verifyEqual(sort(max(G, [], 1) > 0.99), true(1, 3)); % and every source is recovered
[~, k] = max(G(1, :)); tc.verifyEqual(k, 1); % the sinusoid has the largest autocorrelation at lag 4
tc.verifyEqual(sum((W * (x * x' / T)) .* W, 2), ones(3, 1), 'RelTol', 1e-10); % w'*C*w = 1
end

function test_amuse_lag_validation(tc)
x = randn(2, 100);
for tau = {0, -1, 1.5, 100, [1 2], 'a'}
    tc.verifyError(@() amuse(x, tau{1}), 'amuse:tau');
end
end

function c = call3(f)
[a, b, d] = f(); c = {a, b, d};
end
