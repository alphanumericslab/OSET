function tests = test_linear_dynamics_identify_ls
% Unit tests of linear_dynamics_identify_ls (mirroring python/tests/unit/test_linear_dynamics_identify_ls.py): the
% transition matrix and the modes of a known system are recovered (free response: exactly; noise-driven: with the
% noise covariance), a change of dynamics is followed, the order of the eigenvalues, a single channel, and input
% validation.
tests = functiontests(localfunctions);
end

function A = rotation(r, a)
A = r * [cos(a), -sin(a); sin(a), cos(a)];
end

function x = free_response(A, n)
x = zeros(size(A, 1), n); x(:, 1) = 1;
for k = 1 : n - 1
    x(:, k + 1) = A * x(:, k);
end
end

function test_free_response_is_exact(tc)
r = 0.99; a = 0.2; A0 = rotation(r, a);
[A, lam, Q, last] = linear_dynamics_identify_ls(free_response(A0, 300), 20, 5);
tc.verifySize(A, [2 2 56]); tc.verifySize(lam, [2 56]); tc.verifySize(Q, [2 2 56]);
tc.verifyEqual(last, 21 : 5 : 300);
tc.verifyEqual(A, repmat(A0, 1, 1, 56), 'AbsTol', 1e-10);
tc.verifyEqual(abs(lam), r * ones(2, 56), 'AbsTol', 1e-10);
% conjugate pair: the positive angle first
tc.verifyEqual(angle(lam(1, :)), a * ones(1, 56), 'AbsTol', 1e-9);
tc.verifyEqual(angle(lam(2, :)), -a * ones(1, 56), 'AbsTol', 1e-9);
tc.verifyLessThan(max(abs(Q(:))), 1e-20);
end

function test_change_of_dynamics(tc)
x = [free_response(rotation(0.999, 0.1), 400), 5 * free_response(rotation(0.999, 0.4), 400)];
[~, lam, ~, last] = linear_dynamics_identify_ls(x, 30);
a = angle(lam(1, :));
tc.verifyEqual(a(last <= 400), 0.1 * ones(1, sum(last <= 400)), 'AbsTol', 1e-8);
tc.verifyEqual(a(last >= 433), 0.4 * ones(1, sum(last >= 433)), 'AbsTol', 1e-8);
end

function test_noise_driven_system(tc)
rs = RandStream('mt19937ar', 'Seed', 1);
A0 = [0.9 0.2 0; 0 0.5 0.1; 0 0 -0.7];
L = [1 0 0; 0.5 1 0; 0 0.3 2];
x = zeros(3, 20001);
for k = 1 : 20000
    x(:, k + 1) = A0 * x(:, k) + L * randn(rs, 3, 1);
end
[A, lam, Q, last] = linear_dynamics_identify_ls(x, 20000);
tc.verifySize(A, [3 3]); tc.verifyEqual(last, 20001);
tc.verifyEqual(A, A0, 'AbsTol', 0.03);
tc.verifyEqual(Q, L * L', 'AbsTol', 0.15);
% real eigenvalues by decreasing magnitude
tc.verifyEqual(real(lam), [0.9; -0.7; 0.5], 'AbsTol', 0.03);
end

function test_single_channel_and_orientation(tc)
x = 0.8 .^ (0 : 49);
for v = {x, x'}
    [A, lam] = linear_dynamics_identify_ls(v{1}, 10, 10);
    tc.verifySize(A, [1 1 4]);
    tc.verifyEqual(squeeze(A)', 0.8 * ones(1, 4), 'AbsTol', 1e-12);
    tc.verifyEqual(real(lam), 0.8 * ones(1, 4), 'AbsTol', 1e-12);
end
end

function test_bad_input(tc)
x = randn(RandStream('mt19937ar', 'Seed', 0), 2, 50);
for w = [2, 50, 10.5]
    tc.verifyError(@() linear_dynamics_identify_ls(x, w), 'linear_dynamics_identify_ls:wlen');
end
for s = [0, 1.5]
    tc.verifyError(@() linear_dynamics_identify_ls(x, 10, s), 'linear_dynamics_identify_ls:step');
end
end
