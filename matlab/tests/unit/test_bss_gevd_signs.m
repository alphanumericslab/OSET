function tests = test_bss_gevd_signs
% test_bss_gevd_signs - deterministic signs of the GEVD-based component analyses (matlab_issues
%   item 140): sca_nsca, sca_bp, sca_dft, sca_ma (default and legacy = true) and notch_filter_sca
%   call gevd_spd with fix_signs = true, so the entry of largest magnitude of each row of W is
%   positive, W differs from the unsigned decomposition only by row signs, y = W*x and
%   A = pinv(W). Same tests in python/tests/unit/test_bss_gevd_signs.py.
tests = functiontests(localfunctions);
end

function x = mixture()
% 4-channel mixture of two pulse trains and two chirps (as test_bss_gevd)
n = 4000; p1 = zeros(1, n); p2 = p1; p1(50 : 200 : n) = 1; p2(30 : 137 : n) = 1; t = 0 : n - 1;
s = [conv(p1, hanning(31)', 'same'); conv(p2, hanning(21)', 'same'); sin(0.37*t.^1.1); cos(0.11*t.^1.2)];
x = [1 0.5 -0.3 0.2; 0.4 1 0.6 -0.5; -0.2 0.3 1 0.7; 0.6 -0.4 0.2 1] * s;
end

function sg = lead_signs(W)
% sign of the entry of largest magnitude of each row of W
[~, imax] = max(abs(W), [], 2);
sg = sign(W(sub2ind(size(W), (1 : size(W, 1))', imax)));
end

function flipped = check(tc, y, W, A, x, W_unsigned)
% returns true if the unsigned decomposition has a negative row (the old code
% then fails the test; which rows are negative depends on the LAPACK build)
tc.verifyTrue(all(lead_signs(W) > 0)); % deterministic signs
flipped = any(lead_signs(W_unsigned) < 0);
% only the row signs change: same separating vectors and ranking
tc.verifyEqual(W, W_unsigned .* lead_signs(W_unsigned));
tc.verifyEqual(y, W * x);
tc.verifyEqual(A, pinv(W));
end

function W = legacy_gevd(B, C)
% the pre-2026 solver of the sca_* functions, without sign rule
[V, D] = eig(B, C, 'chol'); [~, I] = sort(diag(D), 'descend'); W = V(:, I)';
end

function test_sca_bp_and_legacy_signs(tc)
x = mixture();
xf = bp_filter_dft(x, 0.01, 0.05);
B = xf * xf'; B = (B + B') / 2; C = x * x'; C = (C + C') / 2;
[y, W, A] = sca_bp(x, 0.01, 0.05); f1 = check(tc, y, W, A, x, gevd_spd(B, C));
[y, W, A] = sca_bp(x, 0.01, 0.05, [], true); f2 = check(tc, y, W, A, x, legacy_gevd(B, C));
% f1, f2: whether the unsigned solution had a negative row (true for at least one
% case with the reference LAPACK build, so the old code failed this test there);
% not asserted, since the signs of an unsigned solver depend on the LAPACK build
end

function test_sca_dft_and_legacy_signs(tc)
x = mixture();
for legacy = [false true]
    [y, W, A] = sca_dft(x, 0.01, 0.05, legacy);
    tc.verifyTrue(all(lead_signs(W) > 0));
    tc.verifyEqual(y, W * x);
    tc.verifyEqual(A, pinv(W));
end
end

function test_sca_ma_and_legacy_signs(tc)
x = mixture();
for legacy = [false true]
    [y, W, A] = sca_ma(x, 0.03, 0.02, 2, legacy);
    tc.verifyTrue(all(lead_signs(W) > 0));
    tc.verifyEqual(y, W * x);
    tc.verifyEqual(A, pinv(W));
end
end

function test_sca_nsca_signs(tc)
x = mixture();
I = 1001 : 2000;
xf = bp_filter_dft(x, 0.01, 0.05);
B = xf * xf' / size(xf, 2); B = (B + B') / 2; C = x(:, I) * x(:, I)' / length(I); C = (C + C') / 2;
[y, W, A] = sca_nsca(x, 0.01, 0.05, I, 'forward'); f1 = check(tc, y, W, A, x, gevd_spd(B, C));
[y, W, A] = sca_nsca(x, 0.01, 0.05, I, 'backward'); f2 = check(tc, y, W, A, x, gevd_spd(C, B));
% f1, f2: whether the unsigned solution had a negative row (true for at least one
% case with the reference LAPACK build, so the old code failed this test there);
% not asserted, since the signs of an unsigned solver depend on the LAPACK build
end

function test_notch_filter_sca_signs(tc)
% three channels: a 7.3 Hz rhythm, a chirp and 50 Hz mains, with a fixed mixing matrix
fs = 500; t = (0 : 2999) / fs;
M = [1 0.4 -0.7; -0.3 1 0.5; 0.6 -0.8 1];
x = M * [sin(2*pi*7.3*t); cos(2*pi*(2 + 10*t).*t); sin(2*pi*50*t)];
[s, W, A, B, C] = notch_filter_sca(x, 50, 30, fs);
W_unsigned = gevd_spd(B, C);
tc.verifyTrue(all(lead_signs(W) > 0));
tc.verifyEqual(W, W_unsigned .* lead_signs(W_unsigned));
tc.verifyEqual(s, W * x);
tc.verifyEqual(A, pinv(W));
end
