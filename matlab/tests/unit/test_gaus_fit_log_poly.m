function tests = test_gaus_fit_log_poly
% Unit tests of gaus_fit_log_poly (mirroring python/tests/unit/test_gaus_fit_log_poly.py): exact recovery of a
% noise-free kernel (positive and negative, in s or in samples), the benefit of the reweighting in noise, a second
% wave in the segment, the non-Gaussian cases that return NaN, orientation and input validation.
tests = functiontests(localfunctions);
end

function t = time_axis()
t = (0 : 299) * 0.002; % s
end

function test_exact_kernel(tc)
T = time_axis();
for p = {[0.3 0.04 0.2], [-0.8 0.03 0.3], [1500 0.01 0.45]}
    est = gaus_fit_log_poly(T, gaus_val(T, p{1}));
    tc.verifySize(est, [3 1]); tc.verifyEqual(est', p{1}, 'RelTol', 1e-9);
end
% time in samples, one regression only, another threshold
n = 0 : 399;
tc.verifyEqual(gaus_fit_log_poly(n, gaus_val(n, [2 35 180.5]), 0.5, 1)', [2 35 180.5], 'RelTol', 1e-9);
% a kernel cut by the edge of the segment
tc.verifyEqual(gaus_fit_log_poly(T, gaus_val(T, [1 0.05 0.02]))', [1 0.05 0.02], 'RelTol', 1e-8);
end

function test_noisy_kernel_and_reweighting(tc)
T = time_axis();
rs = RandStream('mt19937ar', 'Seed', 6);
p = [-0.8 0.03 0.3];
plain = zeros(300, 3); weighted = zeros(300, 3);
for i = 1 : 300
    v = gaus_val(T, p) + 0.02 * randn(rs, numel(T), 1);
    plain(i, :) = gaus_fit_log_poly(T, v, 0.05, 1);
    weighted(i, :) = gaus_fit_log_poly(T, v, 0.05, 5);
end
tc.verifyLessThan(abs(mean(weighted) - p), [0.005 0.0005 0.0005]);
% the reweighted fit has a smaller error of the width
tc.verifyLessThan(mean((weighted(:, 2) - p(2)).^2), 0.7 * mean((plain(:, 2) - p(2)).^2));
tc.verifyLessThan(std(weighted), [0.01 0.0005 0.0005]);
end

function test_neighboring_wave_is_left_out(tc)
T = time_axis();
% a T wave and, earlier in the segment, a smaller P-like wave above the threshold
x = gaus_val(T, [0.3 0.04 0.4]) + gaus_val(T, [0.15 0.01 0.1]);
tc.verifyEqual(gaus_fit_log_poly(T, x)', [0.3 0.04 0.4], 'RelTol', 1e-6);
end

function test_not_a_gaussian(tc)
T = time_axis();
tc.verifyTrue(all(isnan(gaus_fit_log_poly(T, zeros(size(T))))));
tc.verifyTrue(all(isnan(gaus_fit_log_poly(T, ones(size(T)))))); % flat: no curvature
tc.verifyTrue(all(isnan(gaus_fit_log_poly(T, 1 + (T - 0.3).^2)))); % convex
spike = zeros(size(T)); spike(101) = 1;
tc.verifyTrue(all(isnan(gaus_fit_log_poly(T, spike)))); % fewer than three samples above the threshold
tc.verifyTrue(all(isnan(gaus_fit_log_poly(T(1 : 2), [1 2]))));
with_nan = gaus_val(T, [1 0.05 0.3]); with_nan(6) = NaN;
tc.verifyTrue(all(isnan(gaus_fit_log_poly(T, with_nan))));
end

function test_orientation(tc)
T = time_axis();
x = gaus_val(T, [0.3 0.04 0.2]);
tc.verifyEqual(gaus_fit_log_poly(T', x'), gaus_fit_log_poly(T, x));
tc.verifyEqual(gaus_fit_log_poly(T, x'), gaus_fit_log_poly(T, x));
end

function test_bad_input(tc)
T = time_axis();
x = gaus_val(T, [0.3 0.04 0.2]);
tc.verifyError(@() gaus_fit_log_poly(T(1 : end - 1), x), 'gaus_fit_log_poly:size');
tc.verifyError(@() gaus_fit_log_poly(T, x, -0.1), 'gaus_fit_log_poly:threshold');
tc.verifyError(@() gaus_fit_log_poly(T, x, 1), 'gaus_fit_log_poly:threshold');
tc.verifyError(@() gaus_fit_log_poly(T, x, 0.2, 0), 'gaus_fit_log_poly:num_iter');
tc.verifyError(@() gaus_fit_log_poly(T, x, 0.2, 1.5), 'gaus_fit_log_poly:num_iter');
end
