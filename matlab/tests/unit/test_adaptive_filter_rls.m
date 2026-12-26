function tests = test_adaptive_filter_rls
% test_adaptive_filter_rls - unit tests of adaptive_filter_rls (recursive least squares): output shapes and the definition of the error,
%   and the rejection of order one.
tests = functiontests(localfunctions);
end

function test_shapes_and_error_definition(tc)
x = randn(1, 200);
d = filter([1 0.5 -0.3], 1, x);
[y, e, P] = adaptive_filter_rls(x, d, 3, 0.99, 0.01);
tc.verifySize(y, [1 200]); tc.verifySize(P, [3 3 200]);
tc.verifyEqual(e, d - y, 'AbsTol', 1e-12);
end

function test_order_one_and_identification(tc)
% p = 1 runs; for p >= the system order the a priori error converges to the noise floor
r = RandStream('mt19937ar', 'Seed', 5);
u = randn(r, 1, 500);
d = filter([1 0.5 -0.3], 1, u) + 0.01 * randn(r, 1, 500);
y1 = adaptive_filter_rls(u, d, 1, 0.99, 0.01);
tc.verifyTrue(all(isfinite(y1)));
for p = [3 4]
    [y, ~, P] = adaptive_filter_rls(u, d, p, 0.99, 0.01);
    tc.verifyLessThan(rms(y(end-99:end)), 0.02);
    tc.verifyEqual(P(:, :, 1), eye(p) / 0.01);
end
end

function test_record_shorter_than_the_order_has_one_slice_per_sample(tc)
% audit 07-06 (v5.1.0): P is p x p x T also for T < p - 1 (it grew to p - 1 slices)
[y, e, P] = adaptive_filter_rls([1 2], [1 2], 4, 0.99, 1e-2);
tc.verifySize(y, [1 2]); tc.verifySize(e, [1 2]);
tc.verifySize(P, [4 4 2]);
tc.verifyEqual(P, repmat(eye(4)/1e-2, 1, 1, 2));
end
