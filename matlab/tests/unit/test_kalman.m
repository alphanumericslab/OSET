function tests = test_kalman
% Kalman filter based tools
tests = functiontests(localfunctions);
end

function setupOnce(tc)
rng(0);
tc.TestData.ar2 = filter(1, [1 -1.5 0.7], randn(1, 1500));
end

function test_arma_kalman_filter_denoises(tc)
ar2 = tc.TestData.ar2;
noisy = ar2 + 0.5 * randn(size(ar2));
[~, ~, y_ks, ~, ~, P_ks, gain] = arma_filter_kalman(noisy, 1, [1 -1.5 0.7], 1, 0.25, [], 15); % no sampling rate: 1% of the signal
tc.verifyLessThan(std(y_ks - ar2), 0.85 * std(noisy - ar2));
tc.verifySize(P_ks, [2 2 1500]); tc.verifySize(gain, [2 1500]);
tc.verifyError(@() arma_filter_kalman(noisy, [1 2 3], [1 -0.5], [], [], [], 15), ?MException);
tc.verifyError(@() arma_filter_kalman(noisy, 1, [1 -0.5], 1, 1, 1, 10, 'bogus'), ?MException);
end

function test_arma_kalman_filter_r_adaptation(tc)
% matlab_issues item 95: with gamma ~= 1, a scalar r is adapted recursively (r(n+1) = gamma*r(n) + ...) and
% tracks a step of the observation noise variance (0.25 -> 4); legacy = true keeps the previous
% adaptation, which blends the given r and stays near it; gamma = 1 is unaffected by legacy
s = filter(1, [1 -1.5 0.7], randn(RandStream('mt19937ar', 'Seed', 3), 1, 6000));
rt = [0.25*ones(1, 3000), 4*ones(1, 3000)];
y = s + sqrt(rt).*randn(RandStream('mt19937ar', 'Seed', 4), 1, 6000);
r = cell(1, 3);
[~, ~, ~, ~, ~, ~, ~, ~, ~, ~, r{1}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 0.99, 100);
[~, ~, ~, ~, ~, ~, ~, ~, ~, ~, r{2}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 0.99, 100, [], [], [], [], true);
tc.verifyEqual(mean(r{1}(2001 : 3000)), 0.25, 'RelTol', 0.3);
tc.verifyEqual(mean(r{1}(5001 : 6000)), 4, 'RelTol', 0.3);
tc.verifyLessThan(mean(r{2}(5001 : 6000)), 0.5); % legacy: near the given r (0.25), far from 4
o = cell(1, 11); n = cell(1, 11);
[o{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 1, 100);
[n{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 1, 100, [], [], [], [], true);
tc.verifyEqual(n, o);
rv = 0.25*ones(1, 6000); rv(100 : 110) = inf; % Inf: missing samples, kept
[~, ~, ~, ~, ~, ~, ~, ~, ~, ~, r{3}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, rv, 0.99, 100);
tc.verifyTrue(all(isinf(r{3}(100 : 110))) && all(isfinite(r{3}([1 : 99, 111 : end]))));
% a vector r keeps the per-sample blend of the code before 2026 (identical to legacy = true)
v = cell(1, 11); vl = cell(1, 11);
[v{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, rv, 0.99, 100);
[vl{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, rv, 0.99, 100, [], [], [], [], true);
tc.verifyEqual(v, vl);
tc.verifyError(@() arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 0.99, 100, [], [], [], [], [1 1]), 'arma_filter_kalman:legacy');
end

function test_arma_kalman_filter_long_innovation_window(tc)
% matlab_issues item 188: an innov_wlen longer than y is capped at length(y) (it stopped with an
% index error), as in Python: same outputs as innov_wlen = length(y)
y = tc.TestData.ar2(1 : 20);
o = cell(1, 11); c = cell(1, 11);
[o{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 0.9, 50);
[c{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], 1, 0.25, 0.9, 20);
tc.verifyEqual(o, c);
tc.verifyTrue(all(isfinite(o{8})));
end

function test_ar_coefficient_tracking(tc)
ar2 = tc.TestData.ar2;
[kf, ks] = tvar_identify_kalman(ar2(:), 2, [0; 0], 1e-5, 1, 1, 1);
tc.verifyEqual(mean(ks(:, end-499 : end), 2)', [-1.5 0.7], 'AbsTol', 0.1);
tc.verifySize(kf, [2 1500]);
[kf_row, ks_row] = tvar_identify_kalman(ar2(:), 2, [0 0], 1e-5, 1, 1, 1); % 2026: a row x0 errored for order > 1
tc.verifyEqual(kf_row, kf); tc.verifyEqual(ks_row, ks);
[~, ~, a_ks] = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, [], 150); % no sampling rate: 1/10 of the signal
tc.verifyEqual(mean(a_ks(:, end-499 : end), 2)', [-1.5 0.7], 'AbsTol', 0.1);
end

function test_tvar_identify_kalman_offset_invariance(tc)
% matlab_issues item 106: the AR model is fitted to the zero-mean signal, so a
% constant offset of the data leaves the coefficients unchanged (they used to
% move from [-0.485 0.190] to [-0.347 0.288] with an offset of 5)
y = filter(1, [1 -1.5 0.7], randn(RandStream('mt19937ar', 'Seed', 2), 1, 2000));
[kf, ks] = tvar_identify_kalman(y, 2, [0; 0], 1e-5, 1, 1, 1);
[kf5, ks5] = tvar_identify_kalman(y + 5, 2, [0; 0], 1e-5, 1, 1, 1);
tc.verifyEqual(kf5, kf, 'AbsTol', 1e-10);
tc.verifyEqual(ks5, ks, 'AbsTol', 1e-10);
end

function test_tvar_identify_kalman_recovers_known_ar2(tc)
% a long stationary AR(2) record (with an offset) and a small process noise:
% the smoothed coefficients settle on the true [-1.5 0.7]
y = 3 + filter(1, [1 -1.5 0.7], randn(RandStream('mt19937ar', 'Seed', 3), 10000, 1));
[kf, ks] = tvar_identify_kalman(y, 2, [0; 0], 1e-7, 1, 1, 1);
tc.verifyEqual(mean(ks(:, end-4999 : end), 2)', [-1.5 0.7], 'AbsTol', 0.03);
tc.verifyEqual(kf(:, end)', [-1.5 0.7], 'AbsTol', 0.05);
end

function test_tvar_identify_kalman_adaptive_q_zero_learns_constant_ar(tc)
% matlab_issues item 110: the default P0 no longer scales with Q, so Q = 0 gives
% recursive least squares (it used to keep every coefficient at 0, with a
% singular smoother). A user-given Q = 0 warns (2026-12-21), on purpose here.
ar2 = tc.TestData.ar2;
tc.verifyWarning(@() tvar_identify_kalman_adaptive(ar2, 2, 0, 1, [], 150), 'tvar_identify_kalman_adaptive:zeroQ');
ws = warning('off', 'tvar_identify_kalman_adaptive:zeroQ');
[~, a_post, a_ks] = tvar_identify_kalman_adaptive(ar2, 2, 0, 1, [], 150);
warning(ws);
tc.verifyEqual(a_post(:, end)', [-1.5 0.7], 'AbsTol', 0.05);
tc.verifyEqual(a_ks, repmat(a_post(:, end), 1, numel(ar2)), 'AbsTol', 1e-8);
end

function test_tvar_identify_kalman_adaptive_requires_q_checks_x0_p0(tc)
ar2 = tc.TestData.ar2;
tc.verifyError(@() tvar_identify_kalman_adaptive(ar2, 2, [], 1, [], 150), 'tvar_identify_kalman_adaptive:Q');
tc.verifyError(@() tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, [], 150, [], [], [0 0 0]), 'tvar_identify_kalman_adaptive:X0');
tc.verifyError(@() tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, [], 150, [], [], [], eye(3)), 'tvar_identify_kalman_adaptive:P0');
end

function test_tvar_identify_kalman_adaptive_legacy_initial_values(tc)
% X0 = 0 and P0 = 1e8 * Q reproduce the output before matlab_issues item 110;
% the deprecated tvar_kalman_sys_identify keeps it, including the default Q = var(y)
ar2 = tc.TestData.ar2;
[~, ~, a_ks] = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, 0.95, 150, [], [], [0; 0], 1e8 * 1e-5);
legacy = [-1.5119485812541162 -1.5127461637103132 -1.5583898469657338
    0.72519122417204451 0.72868000109058872 0.75780687730740259];
tc.verifyEqual(a_ks(:, [1 100 end]), legacy, 'RelTol', 1e-12);
w = warning('off', 'all'); c = onCleanup(@() warning(w));
[~, ~, a_dep] = tvar_kalman_sys_identify(ar2, 2, [], [], [], 150);
legacy_dep = [-1.7190999151414126 -2.0322891615477672 -1.8622486643130998
    0.53870216820709305 1.2944605980045072 1.0671147191108989];
tc.verifyEqual(a_dep(:, [1 100 end]), legacy_dep, 'RelTol', 1e-12);
end

function test_tvar_kalman_sys_identify_arguments_and_missing_samples(tc)
% 7- and 8-argument calls, a matrix Q, and NaN samples skipped without corrupting the run
ar2 = filter(1, [1 -1.5 0.7], randn(RandStream('mt19937ar', 'Seed', 0), 1, 1500));
out7 = cell(1, 11); out8 = cell(1, 11);
[out7{:}] = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, 0.95, 25, []);
[out8{:}] = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, 0.95, 25, [], 4);
tc.verifySize(out7{9}, [2 1500]); tc.verifySize(out8{9}, [2 1500]);
[~, ~, a_q] = tvar_identify_kalman_adaptive(ar2, 2, diag([1e-5 1e-5]), 1, [], 150);
[~, ~, a_s] = tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, [], 150);
tc.verifyEqual(a_q, a_s, 'AbsTol', 1e-12);
y = ar2; y([100 500 501 502]) = nan;
out = cell(1, 11);
[out{:}] = tvar_identify_kalman_adaptive(y, 2, 1e-5, 1, [], 150);
tc.verifyTrue(all(isfinite(out{3}(:))));
tc.verifyTrue(isnan(out{11}(100)) && isnan(out{11}(504)));
tc.verifyEqual(mean(out{3}(:, end-499 : end), 2)', [-1.5 0.7], 'AbsTol', 0.1);
end
