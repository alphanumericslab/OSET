function tests = test_skew
% test_skew - unit tests of skew: symmetric data have zero skewness, and matrices give one value per
%   channel.
tests = functiontests(localfunctions);
end

function test_symmetric_data_has_zero_skew(tc)
[skw, m, sd] = skew([-2 -1 0 1 2]);
tc.verifyLessThan(abs(skw), 1e-12); tc.verifyEqual(m, 0);
tc.verifyEqual(sd, std([-2 -1 0 1 2]), 'AbsTol', 1e-15);
end

function test_matrix_returns_per_channel(tc)
[skw, m, sd] = skew(randn(3, 100));
tc.verifySize(skw, [3 1]); tc.verifySize(m, [3 1]); tc.verifySize(sd, [3 1]);
end

function test_equals_matlab_skewness(tc)
% item 102: identical to skewness(data, flag, 2), NaN samples ignored; independent of the mean
rng(5); X = [-log(rand(1, 100)); randn(1, 100).^3 + 4; rand(1, 100)]; X(3, 7) = NaN;
tc.verifyTrue(isequaln(skew(X), skewness(X, 1, 2)));
tc.verifyTrue(isequaln(skew(X, 0), skewness(X, 0, 2)));
x = X(1, :);
tc.verifyEqual(skew(x + 100), skew(x), 'AbsTol', 1e-10); tc.verifyEqual(skew(x - 100), skew(x), 'AbsTol', 1e-10);
tc.verifyError(@() skew(x, 2), ?MException);
end
