function tests = test_adaptive_filter_lms
% test_adaptive_filter_lms - unit tests of adaptive_filter_lms and adaptive_filter_lms_multi_lag (LMS line enhancer):
%   the residual and the filter output sum to the input, a periodic interference is cancelled from a broadband
%   signal, tap k sees x(i - delay - k) (impulse response), and a delayed AR model is identified at the right
%   delay (item 100).
tests = functiontests(localfunctions);
end

function test_outputs_sum_to_input(tc)
x = 0.1 * randn(1, 300);
[e, n] = adaptive_filter_lms(x, 3, 8, 0.01);
tc.verifyEqual(e + n, x, 'AbsTol', 1e-12);
tc.verifySize(e, [1 300]);
end

function test_cancels_periodic_interference(tc)
t = (0 : 3999) / 1000;
s = 0.05 * randn(1, 4000);
x = s + sin(2*pi*50*t);
e = adaptive_filter_lms(x, 5, 10, 0.005);
tc.verifyLessThan(std(e(end-999 : end) - s(end-999 : end)), 0.2 * std(x));
end

function test_item100_impulse_reaches_taps_at_delay(tc)
% impulse at sample 11 (0-based 10), delay 3, taps 4, mu = 0: n is non-zero at exactly 14..17 (0-based 13..16;
% old code: 0-based 16..19)
x = zeros(1, 30);
x(11) = 1;
[~, n] = adaptive_filter_lms(x, 3, 4, 0);
tc.verifyEqual(find(n), 14 : 17);
[~, nm] = adaptive_filter_lms_multi_lag(x, 3, 3, 4, 0);
tc.verifyEqual(find(nm(:, 1))', 14 : 17);
[~, nm] = adaptive_filter_lms_multi_lag(x, 2, 4, 4, 0);
for d = 2 : 4   % column j is delay mindelay + j - 1
    tc.verifyEqual(find(nm(:, d - 1))', 11 + d : 14 + d);
end
end

function test_item100_identifies_delayed_ar_taps(tc)
% x(i) = 0.5 x(i-5) - 0.3 x(i-6) + v(i): with delay 3 and 4 taps the optimal taps are [0 0 0.5 -0.3]
s = rng;
rng(3);
v = randn(1, 20000);
rng(s);
x = filter(1, [1 0 0 0 0 -0.5 0.3], v);
expected = [0; 0; 0.5; -0.3];
[e, n] = adaptive_filter_lms(x, 3, 4, 0.001);
tc.verifyEqual(taps_from_output(x, n, 3, 4), expected, 'AbsTol', 0.06);
tc.verifyLessThan(std(e(end-2999 : end) - v(end-2999 : end)), 0.2);   % the residual is the innovation
[~, nm] = adaptive_filter_lms_multi_lag(x, 3, 3, 4, 0.001);
tc.verifyEqual(taps_from_output(x, nm(:, 1)', 3, 4), expected, 'AbsTol', 0.06);
tc.verifyEqual(nm(:, 1)', n, 'AbsTol', 1e-12);   % one lag: same as adaptive_filter_lms
end

function w = taps_from_output(x, n, delay, taps)
% least-squares fit of the (slowly varying) taps over the last 3000 samples
idx = (length(x) - 2999 : length(x))';
X = zeros(length(idx), taps);
for k = 0 : taps - 1
    X(:, k + 1) = x(idx - delay - k);
end
w = X \ n(idx)';
end
