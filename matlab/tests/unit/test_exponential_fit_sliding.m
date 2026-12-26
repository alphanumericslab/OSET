function tests = test_exponential_fit_sliding
% Unit tests of exponential_fit_sliding (mirroring python/tests/unit/test_exponential_fit_sliding.py): the rate and
% the fit of an exact exponential (causal and centered windows), where the output is NaN, a change of rate,
% multiplicative noise, orientation and input validation.
tests = functiontests(localfunctions);
end

function test_exact_exponential(tc)
t = (0 : 99) / 10; % s
x = 3 * exp(-0.4 * t);
valid = {11 : 100, 6 : 95};
causal = [true, false];
for i = 1 : 2
    [rate, fit] = exponential_fit_sliding(x, 11, 10, causal(i));
    ok = isfinite(rate);
    tc.verifySize(rate, [1 100]); tc.verifySize(fit, [1 100]);
    tc.verifyEqual(find(ok), valid{i}); tc.verifyEqual(isfinite(fit), ok);
    tc.verifyEqual(rate(ok), -0.4 * ones(1, 90), 'RelTol', 1e-10);
    tc.verifyEqual(fit(ok), x(ok), 'RelTol', 1e-10);
end
end

function test_defaults_and_even_centered_window(tc)
x = 2 .^ (0 : 19); % doubles at every sample
[rate, fit] = exponential_fit_sliding(x, 2);
tc.verifyTrue(isnan(rate(1)));
tc.verifyEqual(rate(2 : end), log(2) * ones(1, 19), 'RelTol', 1e-10);
tc.verifyEqual(fit(2 : end), x(2 : end), 'RelTol', 1e-10);
% an even centered window is increased by one
even = exponential_fit_sliding(x, 4, 1, false);
odd = exponential_fit_sliding(x, 5, 1, false);
tc.verifyTrue(isequaln(even, odd)); tc.verifyEqual(nnz(isnan(even)), 4);
% the whole record as one window
rate = exponential_fit_sliding(x, 20);
tc.verifyEqual(nnz(isfinite(rate)), 1); tc.verifyEqual(rate(end), log(2), 'RelTol', 1e-10);
end

function test_change_of_rate(tc)
fs = 50;
t = (0 : 599) / fs;
x = exp(0.5 * t); % growth, then decay
x(t >= 6) = exp(3) * exp(-1.5 * (t(t >= 6) - 6));
causal = exponential_fit_sliding(x, 51, fs);
centered = exponential_fit_sliding(x, 51, fs, false);
tc.verifyEqual(causal(51 : 300), 0.5 * ones(1, 250), 'AbsTol', 1e-8);
tc.verifyEqual(causal(352 : end), -1.5 * ones(1, 249), 'AbsTol', 1e-8);
tc.verifyEqual(centered(26 : 275), 0.5 * ones(1, 250), 'AbsTol', 1e-8);
tc.verifyEqual(centered(327 : 575), -1.5 * ones(1, 249), 'AbsTol', 1e-8);
% the centered window sees the change half a window earlier than the causal one
tc.verifyEqual(find(centered < -0.5, 1) + 25, find(causal < -0.5, 1));
end

function test_multiplicative_noise(tc)
rs = RandStream('mt19937ar', 'Seed', 0);
fs = 100;
t = (0 : 3999) / fs;
x = 5 * exp(-0.2 * t) .* exp(0.05 * randn(rs, 1, numel(t)));
[rate, fit] = exponential_fit_sliding(x, 1001, fs, false);
ok = isfinite(rate);
tc.verifyLessThan(abs(mean(rate(ok)) + 0.2), 0.005); tc.verifyLessThan(std(rate(ok)), 0.01);
tc.verifyLessThan(max(abs(fit(ok) ./ (5 * exp(-0.2 * t(ok))) - 1)), 0.02);
end

function test_orientation(tc)
x = exp(0.1 * (0 : 29));
[r1, f1] = exponential_fit_sliding(x, 5);
[r2, f2] = exponential_fit_sliding(x', 5);
tc.verifyTrue(isequaln(r1, r2) && isequaln(f1, f2)); tc.verifySize(r2, [1 30]);
end

function test_bad_input(tc)
x = exp(0.1 * (0 : 29));
for v = {[x 0], -x, [x NaN], []}
    tc.verifyError(@() exponential_fit_sliding(v{1}, 5), 'exponential_fit_sliding:x');
end
for w = [1, 31, 5.5]
    tc.verifyError(@() exponential_fit_sliding(x, w), 'exponential_fit_sliding:wlen');
end
tc.verifyError(@() exponential_fit_sliding(x, 30, 1, false), 'exponential_fit_sliding:wlen');
tc.verifyError(@() exponential_fit_sliding(x, 5, 0), 'exponential_fit_sliding:fs');
tc.verifyError(@() exponential_fit_sliding(x, 5, -1), 'exponential_fit_sliding:fs');
end
