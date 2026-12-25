function tests = test_common_mode_noise_canceller
% test_common_mode_noise_canceller - unit tests of common_mode_noise_canceller: a rank-one common-mode component is
%   removed, the channel means are returned, and lambda = 0 disables the smoothing.
tests = functiontests(localfunctions);
end

function test_removes_rank_one_common_mode(tc)
cm = sin(linspace(0, 20, 600));
x = 0.01 * randn(4, 600) + (1 : 4)' * cm;
[x_den, x_sm, s, alpha, bl] = common_mode_noise_canceller(x, 100);
tc.verifyEmpty(bl);
tc.verifySize(alpha, [4 1]); tc.verifySize(s, [1 600]);
tc.verifyLessThan(std(x_den(:)), 0.05 * std(x(:)));
tc.verifySize(x_sm, size(x));
end

function test_mean_removal_returns_channel_means(tc)
x = randn(3, 200) + 5;
[~, ~, ~, ~, bl] = common_mode_noise_canceller(x, 100, 0);
tc.verifyEqual(bl, mean(x, 2), 'AbsTol', 1e-12);
end

function test_lambda_zero_disables_smoothing(tc)
x = randn(3, 200);
[x_den, x_sm] = common_mode_noise_canceller(x, 100, [], 5, 0);
tc.verifyEqual(x_den, x_sm);
end
