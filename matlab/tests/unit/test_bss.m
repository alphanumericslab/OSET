function tests = test_bss
% test_bss - unit tests of the source separation methods on synthetic mixtures: NSCA isolates a source
%   active in a burst, PiCA ranks the periodic source first, and jade_r separates non-Gaussian sources.
tests = functiontests(localfunctions);
end

function test_nsca_separates_a_burst(tc)
rng(0);
s = randn(3, 1000); s(1, 601 : 800) = 20 * s(1, 601 : 800);
x = randn(3) * s;
[y, W, A, ~, ~, lam] = nsca(x, 601 : 800, 1 : 1000);
tc.verifyTrue(all(diff(lam) <= 0));
tc.verifyEqual(W * A, eye(3), 'AbsTol', 1e-9);
c = corrcoef(y(1, :), s(1, :));
tc.verifyGreaterThan(abs(c(1, 2)), 0.99);
tc.verifyError(@() nsca(x, 1 : 2, 3 : 4, 'BOGUS'), ?MException);
end

function test_pica_ranks_periodic_source_first(tc)
rng(1);
n = 2000; peaks = zeros(1, n); peaks(51 : 100 : n) = 1;
periodic = conv(peaks, hanning(21)', 'same');
s = [periodic; randn(2, n)];
x = randn(3) * s;
y = pica(x, peaks);
c = corrcoef(y(1, :), periodic);
tc.verifyGreaterThan(abs(c(1, 2)), 0.95);
end

function test_pica_mode_2_with_indefinite_second_matrix(tc)
% legacy = true (the implementation before 2026, matlab_issues item 132): the lagged covariance of
% the second peak train is not positive definite in general: eig(A, AA, 'chol') then uses the QZ
% algorithm (no error); the Python port does the same
n = 4000; p1 = zeros(1, n); p2 = p1; p1(50 : 200 : n) = 1; p2(30 : 137 : n) = 1; t = 0 : n - 1;
s = [conv(p1, hanning(31)', 'same'); conv(p2, hanning(21)', 'same'); sin(0.37*t.^1.1); cos(0.11*t.^1.2)];
x = [1 0.5 -0.3 0.2; 0.4 1 0.6 -0.5; -0.2 0.3 1 0.7; 0.6 -0.4 0.2 1] * s;
[y, W, A] = pica(x, p1, p2, 2, true);
tc.verifyTrue(isreal(y) && all(isfinite(y(:))));
tc.verifyEqual(y, real(W * x), 'AbsTol', 1e-10);
tc.verifyEqual(W * A, eye(4), 'AbsTol', 1e-8);
tc.verifyEqual(W, [-0.9262 1 -0.9893 0.5501; -0.8704 0.5021 -0.7550 1; ...
    1 -0.9722 0.3276 -0.9076; -0.4036 0.7380 -0.7645 1], 'AbsTol', 1e-4); % same values in Python
end

function test_jade_r_separates_non_gaussian_sources(tc)
rng(2);
n = 4000;
s = [sign(sin(2*pi*(0:n-1)/50)); 2*rand(1, n) - 1; log(rand(1, n)./rand(1, n))];
x = randn(3) * s;
B = jade_r(x);
G = abs(corr((B*x)', s'));
tc.verifyTrue(all(max(G, [], 2) > 0.98));
tc.verifyTrue(all(B(:, 1) >= 0));
tc.verifyEqual(size(jade_r(x, 2)), [2 3]);
tc.verifyError(@() jade_r(x, 4), 'jade_r:sources'); % more sources than sensors (open issue 15)
end
