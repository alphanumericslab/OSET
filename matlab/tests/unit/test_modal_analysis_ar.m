function tests = test_modal_analysis_ar
% Unit tests of modal_analysis_ar (mirroring python/tests/unit/test_modal_analysis_ar.py): the frequency, decay
% time, damping and dominance of a noise-driven resonance (both estimators), the modes of a known impulse response,
% two real modes, the surrogate threshold and its reproducibility, constant windows, and input validation.
tests = functiontests(localfunctions);
end

function x = resonance(n, seed)
fs = 4; f0 = 0.25; r0 = 0.97;
e = randn(RandStream('mt19937ar', 'Seed', seed), 1, n);
x = filter(1, [1, -2 * r0 * cos(2 * pi * f0 / fs), r0 ^ 2], e);
end

function test_resonance(tc)
fs = 4; f0 = 0.25; r0 = 0.97;
for method = {'burg', 'ls'}
    rng(1);
    m = modal_analysis_ar(resonance(3000, 5), fs, 4, 200, 20, method{1}, 2);
    nw = numel(m.last);
    tc.verifySize(m.freq, [4 nw]); tc.verifySize(m.poles, [4 nw]); tc.verifySize(m.dominance, [1 nw]);
    tc.verifyEqual(m.last, 204 : 20 : 3000);
    tc.verifyEqual(median(m.dominant_freq, 'omitnan'), f0, 'AbsTol', 0.02);
    tc.verifyEqual(sum(m.share, 1, 'omitnan'), ones(1, nw), 'AbsTol', 1e-12);
    tc.verifyGreaterThan(median(m.dominance, 'omitnan'), m.dominance_threshold);
    tc.verifyGreaterThan(m.dominance_threshold, 0.25);
    share = m.share; share(isnan(share)) = 0;
    [~, k] = max(share, [], 1);
    idx = sub2ind(size(share), k, 1 : nw);
    tc.verifyEqual(median(m.tau(idx)), -1 / (fs * log(r0)), 'RelTol', 0.35);
    % damping ratio of the pole r exp(j a): -log(r) / sqrt(log(r)^2 + a^2)
    zeta = -log(r0) / hypot(log(r0), 2 * pi * f0 / fs);
    tc.verifyEqual(median(m.damping(idx)), zeta, 'RelTol', 0.4);
    tc.verifyTrue(all(m.n_effective >= 1 & m.n_effective <= 4));
end
end

function test_exact_poles_of_a_noiseless_ar2(tc)
% free response of an AR(2) resonance: the least-squares fit of order 2 recovers its poles exactly
fs = 4; f0 = 0.25; r0 = 0.97; a = 2 * pi * f0 / fs;
x = filter(1, [1, -2 * r0 * cos(a), r0 ^ 2], [1, zeros(1, 199)]);
m = modal_analysis_ar(x, fs, 2, 100, 50, 'ls');
nw = numel(m.last);
tc.verifyEqual(m.poles(2, :), r0 * exp(1i * a) * ones(1, nw), 'AbsTol', 1e-8);
tc.verifyEqual(m.poles(1, :), r0 * exp(-1i * a) * ones(1, nw), 'AbsTol', 1e-8);
tc.verifyEqual(m.freq(2, :), f0 * ones(1, nw), 'AbsTol', 1e-8);
tc.verifyTrue(all(isnan(m.freq(1, :)))); % one row per conjugate pair
tc.verifyEqual(m.tau(2, :), -1 / (fs * log(r0)) * ones(1, nw), 'RelTol', 1e-6);
tc.verifyEqual(m.share(2, :), ones(1, nw)); tc.verifyEqual(m.dominance, ones(1, nw));
tc.verifyEqual(m.n_effective, ones(1, nw));
tc.verifyTrue(isnan(m.dominance_threshold));
end

function test_two_real_modes(tc)
% x(k) = 0.9^k + (-0.5)^k: real poles 0.9 (0 Hz) and -0.5 (fs/2), sorted by angle
k = 0 : 119;
x = 0.9 .^ k + (-0.5) .^ k;
m = modal_analysis_ar(x, 10, 2, 30, 30, 'ls');
tc.verifyEqual(m.poles(:, 1), complex([0.9; -0.5]), 'AbsTol', 1e-8);
tc.verifyEqual(m.freq(:, 1), [0; 5], 'AbsTol', 1e-8);
tc.verifyEqual(m.tau(:, 1), [-0.1 / log(0.9); -0.1 / log(0.5)], 'RelTol', 1e-6);
tc.verifyEqual(m.damping(:, 1), [1; log(2) / hypot(log(2), pi)], 'AbsTol', 1e-6);
tc.verifyEqual(m.dominant_freq(1), 0);
end

function test_white_noise_is_below_its_threshold_and_seeded(tc)
x = randn(RandStream('mt19937ar', 'Seed', 11), 1, 1500);
rng(4); m1 = modal_analysis_ar(x, 1, 6, 100, 25, [], 5, 95);
rng(4); m2 = modal_analysis_ar(x, 1, 6, 100, 25, [], 5, 95);
tc.verifyEqual(m1.dominance_threshold, m2.dominance_threshold);
tc.verifyLessThan(mean(m1.dominance > m1.dominance_threshold), 0.25);
rng(4); m3 = modal_analysis_ar(x, 1, 6, 100, 25, [], 5, 50);
tc.verifyLessThan(m3.dominance_threshold, m1.dominance_threshold);
end

function test_constant_window_and_orientation(tc)
x = [zeros(1, 100), resonance(400, 5)];
m = modal_analysis_ar(x', 4, 4, 40, 10);
flat = m.last <= 100;
tc.verifyTrue(all(isnan(m.poles(:, flat)), 'all') && all(isnan(m.dominance(flat))));
tc.verifyTrue(all(isnan(m.dominant_freq(flat))) && all(isfinite(m.dominance(m.last > 151))));
end

function test_bad_input(tc)
x = resonance(200, 5);
tc.verifyError(@() modal_analysis_ar(x, 4, 7, 60, 1, 'yule'), 'modal_analysis_ar:method');
tc.verifyError(@() modal_analysis_ar(x, 4, 0), 'modal_analysis_ar:arguments');
tc.verifyError(@() modal_analysis_ar(x, 4, 2.5), 'modal_analysis_ar:arguments');
tc.verifyError(@() modal_analysis_ar(x, 4, 7, 0), 'modal_analysis_ar:arguments');
tc.verifyError(@() modal_analysis_ar(x, 4, 7, 60, 0), 'modal_analysis_ar:arguments');
tc.verifyError(@() modal_analysis_ar(x, 4, 7, 60, 1, 'burg', -1), 'modal_analysis_ar:arguments');
tc.verifyError(@() modal_analysis_ar(x, 4, 7, 200), 'modal_analysis_ar:length');
end
