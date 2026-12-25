function tests = test_polynomial_fit
% test_polynomial_fit - unit tests of polynomial_fit: an exact polynomial is recovered, the least-squares and
%   pseudo-inverse methods agree, and invalid inputs are rejected.
tests = functiontests(localfunctions);
end

function test_exact_polynomial_recovered(tc)
fs = 50; t = (0 : 199) / fs;
x = 2 - t + 0.5 * t.^2;
[y, p] = polynomial_fit(x, fs, 2);
tc.verifyEqual(p', [2 -1 0.5], 'AbsTol', 1e-8);
tc.verifyEqual(y, x, 'AbsTol', 1e-8);
end

function test_methods_agree_and_validation(tc)
x = randn(1, 100);
[~, p1] = polynomial_fit(x, 10, 1);
[~, p2] = polynomial_fit(x, 10, 1, 'PINV');
tc.verifyEqual(p1, p2, 'AbsTol', 1e-10);
tc.verifyError(@() polynomial_fit(x, 10, -1), ?MException);
tc.verifyError(@() polynomial_fit(x, 10, 1, 'QR'), ?MException);
end
