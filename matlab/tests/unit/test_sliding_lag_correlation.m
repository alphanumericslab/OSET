function tests = test_sliding_lag_correlation
% Unit tests of sliding_lag_correlation (mirroring python/tests/unit/test_sliding_lag_correlation.py): the delay of
% a delayed, scaled copy is recovered with a correlation of 1, a delay that changes along the record is followed,
% the correlation does not depend on gains or (with remove_mean) offsets, constant segments give 0, vectors of any
% orientation, and input validation.
tests = functiontests(localfunctions);
end

function x = noise(n)
rng(7);
x = bandlimited_noise_gen(n, 100, 0.5, 5)';
end

function test_piecewise_delay_and_gain(tc)
% y is x delayed by 12 samples in the first half and advanced by 8 in the second, with a gain of 7
x = noise(6000);
d = circshift(x, 12); a = circshift(x, -8);
y = 7 * [d(1 : 3000), a(3001 : end)];
[c, lag] = sliding_lag_correlation(x, y, 401, 30);
tc.verifySize(c, [1 6000]); tc.verifySize(lag, [1 6000]);
tc.verifyTrue(all(lag(301 : 2700) == 12) && all(lag(3301 : 5700) == -8));
tc.verifyGreaterThan(min(c(301 : 2700)), 1 - 1e-9);
tc.verifyLessThanOrEqual(max(abs(c)), 1);
end

function test_sign_and_offsets(tc)
x = noise(3000);
y = [zeros(1, 5), x(1 : end - 5)];
[c0, l0] = sliding_lag_correlation(x, y, 201, 10);
% an inverted copy has the correlation -1 at the same lag; offsets have no effect with remove_mean
[c1, l1] = sliding_lag_correlation(x + 100, -2 * y - 50, 201, 10);
k = 201 : 2800;
tc.verifyTrue(all(l0(k) == 5) && isequal(l1(k), l0(k)));
tc.verifyEqual(c1(k), -c0(k), 'AbsTol', 1e-6);
% without the mean removal, the offsets dominate and the correlation is near 1 at every lag
c2 = sliding_lag_correlation(x + 100, y + 100, 201, 10, false);
tc.verifyGreaterThan(min(c2(k)), 0.999);
% zero-mean signals: the two definitions nearly agree over long windows
[c3, l3] = sliding_lag_correlation(x, y, 1001, 10, false);
tc.verifyTrue(all(l3(601 : 2400) == 5));
tc.verifyGreaterThan(min(c3(601 : 2400)), 1 - 1e-9);
end

function test_even_window_orientation_and_zero_lag(tc)
x = noise(1000);
y = fliplr(x);
[c1, l1] = sliding_lag_correlation(x, y, 100, 4);
[c2, l2] = sliding_lag_correlation(x', y, 101, 4);
tc.verifyEqual(c1, c2); tc.verifyEqual(l1, l2);
% max_lag 0: the sliding correlation coefficient, checked against a direct computation
[c, lag] = sliding_lag_correlation(x, y, 101, 0);
tc.verifyFalse(any(lag));
r = corrcoef(x(451 : 551), y(451 : 551));
tc.verifyEqual(c(501), r(1, 2), 'AbsTol', 1e-9);
r = corrcoef(x(1 : 61), y(1 : 61)); % truncated window
tc.verifyEqual(c(11), r(1, 2), 'AbsTol', 1e-9);
end

function corr = two_pass(x, y, wlen, max_lag)
% correlation of largest magnitude over the lags, with the mean of each segment removed explicitly
n = numel(x); half = floor(wlen / 2);
corr = zeros(1, n);
for k = -max_lag : max_lag
    shifted = zeros(1, n);
    shifted(1 + max(0, -k) : n - max(0, k)) = y(1 + max(0, k) : n + min(0, k));
    for i = 1 : n
        m = max(1, i - half) : min(n, i + half);
        a = x(m) - x(m(1)); a = a - mean(a);
        b = shifted(m) - shifted(m(1)); b = b - mean(b);
        r = (a * b') / sqrt((a * a') * (b * b'));
        if abs(r) > abs(corr(i)), corr(i) = r; end
    end
end
end

function test_offsets_steps_and_drifts_keep_the_precision(tc)
rs = RandStream('mt19937ar', 'Seed', 4);
x = randn(rs, 1, 1000);
t = 0 : 999;
% a signal is fully correlated with itself at lag 0
for base = {0, 1e7, 1e8, 1e8 * (t > 420), 1e5 * t}
    tc.verifyGreaterThan(min(sliding_lag_correlation(x + base{1}, x + base{1}, 51, 0)), 1 - 1e-12);
end
% below the resolution of the samples (2 at 1e16, for a standard deviation of 1e-3), nothing is left to correlate
tc.verifyFalse(any(sliding_lag_correlation(1e-3 * x + 1e16, 1e-3 * x + 1e16, 51, 0)));
% against the explicit removal of the mean of each segment
x = x(1 : 300); t = t(1 : 300);
y = circshift(x, 3) + 0.3 * randn(rs, 1, 300);
bases = {0, 0; 1e8, -1e7; 1e8 * (t > 120), 1e7 * (t > 200); 1e5 * t, -3e4 * t; 1e8 * (t == 150), 0};
for i = 1 : size(bases, 1)
    corr = sliding_lag_correlation(x + bases{i, 1}, y + bases{i, 2}, 41, 4);
    tc.verifyEqual(corr, two_pass(x + bases{i, 1}, y + bases{i, 2}, 41, 4), 'AbsTol', 1e-10);
end
end

function test_constant_segments_give_zero(tc)
x = noise(2000);
y = x; y(801 : 1200) = 3;
[c, lag] = sliding_lag_correlation(x, y, 51, 5);
tc.verifyFalse(any(c(841 : 1160)) || any(lag(841 : 1160)));
tc.verifyTrue(all(isfinite(c)));
c = sliding_lag_correlation(zeros(1, 100), zeros(1, 100), 11, 3);
tc.verifyFalse(any(c));
end

function test_bad_input(tc)
x = 0 : 49;
tc.verifyError(@() sliding_lag_correlation(x, x(1 : end - 1), 11, 3), 'sliding_lag_correlation:length');
bad = [0, 51, 11.5];
for w = bad
    tc.verifyError(@() sliding_lag_correlation(x, x, w, 3), 'sliding_lag_correlation:wlen');
end
bad = [-1, 50, 2.5];
for m = bad
    tc.verifyError(@() sliding_lag_correlation(x, x, 11, m), 'sliding_lag_correlation:max_lag');
end
end
