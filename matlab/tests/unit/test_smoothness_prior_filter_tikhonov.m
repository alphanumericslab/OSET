function tests = test_smoothness_prior_filter_tikhonov
% test_smoothness_prior_filter_tikhonov - unit tests of smoothness_prior_filter_tikhonov: lambda = 0 is the identity, a second-order
%   penalty preserves a linear trend, and a difference order equals the corresponding
%   filter coefficients.
tests = functiontests(localfunctions);
end

function test_lambda_zero_is_identity(tc)
x = randn(2, 50);
tc.verifyEqual(smoothness_prior_filter_tikhonov(x, 2, 0), x, 'AbsTol', 1e-12);
end

function test_linear_trend_preserved_by_second_order(tc)
x = linspace(0, 1, 80);
tc.verifyEqual(smoothness_prior_filter_tikhonov(x, 2, 1e3), x, 'AbsTol', 1e-8);
end

function test_sparse_system_equals_dense_solution(tc)
% the banded system matrix (2026) gives the dense solution x / (lambda*D'*D + I)
rng(0); x = cumsum(randn(2, 300), 2); lambda = 100; h = [1 -2 1]; N = 300;
D = toeplitz([h(1), zeros(1, N - 3)], [h, zeros(1, N - 3)]);
y = smoothness_prior_filter_tikhonov(x, 2, lambda);
tc.verifyFalse(issparse(y));
tc.verifyEqual(y, x / (lambda * (D' * D) + eye(N)), 'AbsTol', 1e-10);
end

function test_order_equals_filter_coefficients(tc)
x = randn(1, 60);
tc.verifyEqual(smoothness_prior_filter_tikhonov(x, 2, 5), smoothness_prior_filter_tikhonov(x, [1 -2 1], 5), ...
    'AbsTol', 1e-12);
end

function test_column_vector_is_one_channel(tc)
% a column vector is smoothed as one channel and returned as a column (as in Python)
rng(1); x = cumsum(randn(1, 120));
y_row = smoothness_prior_filter_tikhonov(x, 2, 50);
y_col = smoothness_prior_filter_tikhonov(x.', 2, 50);
tc.verifySize(y_col, [120, 1]);
tc.verifyEqual(y_col, y_row.', 'AbsTol', 1e-12);
end
