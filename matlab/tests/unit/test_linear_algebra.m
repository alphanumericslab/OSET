function tests = test_linear_algebra
% Subspace and matrix decomposition tools
tests = functiontests(localfunctions);
end

function test_rotation_matrix_is_orthonormal(tc)
R = rotation_matrix_3d(0.3, -0.7, 1.2);
tc.verifyEqual(R * R', eye(3), 'AbsTol', 1e-14);
tc.verifyEqual(det(R), 1, 'AbsTol', 1e-12);
end

function test_polar_decomposition_reconstructs(tc)
A = randn(4);
[Q, P] = polar_decomposition(A); tc.verifyEqual(Q * P, A, 'AbsTol', 1e-12);
[Q, P] = polar_decomposition(A, 'left'); tc.verifyEqual(P * Q, A, 'AbsTol', 1e-12);
tc.verifyError(@() polar_decomposition(randn(3, 2)), ?MException);
end

function test_generalized_svd_constraints(tc)
A = randn(4, 3);
M = randn(4); X = M*M' + 4*eye(4);
M = randn(3); Y = M*M' + 3*eye(3);
[U, ~, V] = generalized_svd(A, X, Y);
tc.verifyEqual(U' * X * U, eye(4), 'AbsTol', 1e-10);
tc.verifyEqual(V' * Y * V, eye(3), 'AbsTol', 1e-10);
end

function test_subspace_angles(tc)
A = randn(6, 3);
c = subspace_principal_angles(A, A * randn(3, 2));
tc.verifyEqual(c, ones(2, 1), 'AbsTol', 1e-12);
ang = column_subspace_angle(eye(3), eye(3));
tc.verifyEqual(diag(ang), zeros(3, 1), 'AbsTol', 1e-6);
tc.verifyEqual(ang(1, 2), 90, 'AbsTol', 1e-12);
tc.verifyError(@() subspace_principal_angles(A(:, 1), A), ?MException);
% 2026: (anti)parallel columns give real angles (the unclamped cosine gave complex ones)
rng(0); ok = true;
for k = 1 : 2000
    v = randn(5, 1); g = randn;
    a = column_subspace_angle(v, g * v);
    ok = ok && isreal(a) && abs(a - 90 * (1 - sign(g))) < 1e-5;
end
tc.verifyTrue(ok);
end

function test_subspace_mapping_recovers_scaling_and_rotation(tc)
B = randn(8, 3);
R0 = rotation_matrix_3d(0.2, 0.4, -0.3);
[~, R, e] = subspace_mapping(B * diag([2 0.5 1.5]) * R0, B, 50, 'rotate');
tc.verifyLessThan(e, 1e-6); tc.verifyGreaterThan(det(R), 0);
tc.verifyError(@() subspace_mapping(B, B(:, 1:2)), ?MException);
end

function test_random_matrices_respect_angle(tc)
rng(0);
[A, B, ang] = random_mat_max_col_space_ang(30, 8, 2, 1);
tc.verifyGreaterThanOrEqual(min(ang), 30); tc.verifySize(A, [8 2]); tc.verifySize(B, [8 2]);
tc.verifyTrue(issues_warning(@() random_mat_max_col_space_ang(89.9, 8, 2, 1, 3)));
% 2026: a pair found on the last allowed trial is returned (it was discarded)
rng(3); [A, B, ang] = random_mat_max_col_space_ang(1, 8, 2, 1, 1);
tc.verifySize(A, [8 2]); tc.verifySize(B, [8 2]); tc.verifyGreaterThanOrEqual(min(ang), 1);
% the outputs were unassigned for an undefined flag and when no trial was made
tc.verifyError(@() random_mat_max_col_space_ang(30, 5, 3, 2), ?MException);
[A, ~, ang] = random_mat_max_col_space_ang(0, 5, 3, 1); tc.verifySize(A, [5 3]); tc.verifySize(ang, [3 1]);
[A, ~, ang] = random_mat_max_col_space_ang(90, 5, 3, 0); tc.verifySize(A, [5 3]); tc.verifyLessThanOrEqual(max(ang), 90);
end

function test_dimension_estimation_counts_sources(tc)
s = 10 * randn(2, 2000);
x = randn(6, 2) * s + randn(6, 2000);
[lambda, ~, ~, ~, ~, ENS, fh] = dimension_estimation(x, 1.2);
tc.verifyEqual(ENS, 2); tc.verifyTrue(all(diff(lambda) <= 0)); tc.verifyEmpty(fh);
% 2026 (plots): the threshold line is at the detection threshold noisevar*ENSTh
vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
restore = onCleanup(@() set(0, 'DefaultFigureVisible', vis));
[~, ~, ~, ~, ENSTh, ~, fh] = dimension_estimation(x, 1.2, 1);
ln = findobj(fh(3), 'Type', 'line', 'LineStyle', '--');
tc.verifyEqual(unique(get(ln, 'YData')), 1.2 * ENSTh, 'RelTol', 1e-12);
close(fh);
% fewer samples than channels (item 112: geomean errored in 19 of these 20 cases): eigenvalues
% clamped at 0, the criteria on the N - 1 = 3 non-zero ones, Inf for k = 3; the plots work
for sd = 1 : 20
    rng(sd); y = randn(6, 4);
    [lambda, AIC, MDL, NEW] = dimension_estimation(y, 1);
    tc.verifyTrue(all(lambda >= 0)); tc.verifyEqual(nnz(lambda), 3);
    tc.verifyTrue(all(isfinite([AIC(1:3) MDL(1:3) NEW(1:3)])));
    tc.verifyEqual([AIC(4) MDL(4) NEW(4)], inf(1, 3));
    [~, ~, ~, ~, ~, ~, fh] = dimension_estimation(y, 1, 1);
    tc.verifyNumElements(fh, 3); close(fh);
end
% N < L, 3 sources in 64 channels, 20 samples: MDL and NEW find them
rng(7);
y = randn(64, 3) * (3 * randn(3, 20)) + randn(64, 20);
[~, ~, MDL, NEW] = dimension_estimation(y, 1);
[~, kM] = min(MDL); [~, kN] = min(NEW);
tc.verifyEqual([kM kN] - 1, [3 3]);
end

function test_dimension_estimation_ens_rule(tc)
% item 193: white noise with zero sources. 'bbp' (default, 1 + sqrt(L/N)) counts noise
% eigenvalues (the documented means); 'mp' ((1 + sqrt(L/N))^2, Marchenko-Pastur edge) about 0
rng(3);
LN = [19 64; 8 1000; 32 256];
bbp_mean = [3.6 1.6 6.2];
for c = 1 : 3
    L = LN(c, 1); N = LN(c, 2);
    ens_bbp = zeros(1, 200); ens_mp = zeros(1, 200);
    for t = 1 : 200
        w = randn(L, N);
        [~, ~, ~, ~, ~, ens_bbp(t)] = dimension_estimation(w, 1);
        [~, ~, ~, ~, ENSTh, ens_mp(t)] = dimension_estimation(w, 1, [], 'mp');
    end
    tc.verifyLessThan(abs(mean(ens_bbp) - bbp_mean(c)), 0.4);
    tc.verifyLessThan(mean(ens_mp), 0.3);
    tc.verifyEqual(ENSTh, (1 + sqrt(L/N))^2, 'RelTol', 1e-12);
end
[~, ~, ~, ~, ENSTh] = dimension_estimation(w, 1, false, 'bbp');
tc.verifyEqual(ENSTh, 1 + sqrt(L/N), 'RelTol', 1e-12);
% an empty rule ('' or "") gives the default
[~, ~, ~, ~, ENSTh] = dimension_estimation(w, 1, false, '');
tc.verifyEqual(ENSTh, 1 + sqrt(L/N), 'RelTol', 1e-12);
[~, ~, ~, ~, ENSTh] = dimension_estimation(w, 1, false, "");
tc.verifyEqual(ENSTh, 1 + sqrt(L/N), 'RelTol', 1e-12);
% the plot threshold and label follow the rule
vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
restore = onCleanup(@() set(0, 'DefaultFigureVisible', vis));
[~, ~, ~, ~, ~, ~, fh] = dimension_estimation(w, 2, true, 'MP');
ln = findobj(fh(3), 'Type', 'line', 'LineStyle', '--');
tc.verifyEqual(unique(get(ln, 'YData')), 2 * (1 + sqrt(L/N))^2, 'RelTol', 1e-12);
tx = findobj(fh(3), 'Type', 'text');
tc.verifyTrue(endsWith(get(tx(1), 'String'), ')^2$'));
close(fh);
tc.verifyError(@() dimension_estimation(w, 1, false, 'other'), 'dimension_estimation:ens_rule');
end

function test_laplacian_eigenmap_shapes(tc)
C = zeros(3, 3, 4);
for k = 1 : 4, C(:, :, k) = k * eye(3); end
[V, d, delta] = laplacian_eigenmap(C, 1);
tc.verifySize(V, [4 4]); tc.verifyTrue(all(diff(d) <= 0));
tc.verifyEqual(delta, delta', 'AbsTol', 1e-12);
end
