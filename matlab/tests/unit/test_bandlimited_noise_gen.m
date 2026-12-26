function tests = test_bandlimited_noise_gen
% Unit tests of bandlimited_noise_gen (mirroring python/tests/unit/test_bandlimited_noise_gen.py): zero mean and
% unit standard deviation, the power is inside the band, reproducible after rng, the known answer from the draws,
% and input validation.
tests = functiontests(localfunctions);
end

function test_unit_variance_and_band(tc)
rng(0);
y = bandlimited_noise_gen(20000, 100, 5, 10);
tc.verifySize(y, [20000 1]);
tc.verifyLessThan(abs(mean(y)), 1e-12);
tc.verifyEqual(std(y), 1, 'AbsTol', 1e-12);
p = abs(fft(y)) .^ 2; p = p(1 : 10001);
f = (0 : 10000)' * 100 / 20000;
tc.verifyGreaterThan(sum(p(f > 3 & f < 14)) / sum(p), 0.97);
tc.verifyGreaterThan(sum(p(f >= 5 & f <= 10)) / sum(p), 0.75);
end

function test_reproducible_and_draws(tc)
rng(3); a = bandlimited_noise_gen(500, 250, 1, 40, 4);
rng(3); b = bandlimited_noise_gen(500, 250, 1, 40, 4);
tc.verifyEqual(a, b);
% known answer: the central part of the filtered draws, normalized
rng(3); w = randn(500 + 2 * 750, 1);
u = butterworth_filter_zero_phase(w, 250, [1 40], btype='bandpass', order=4);
u = u(751 : 1250);
tc.verifyEqual(a, (u - mean(u)) / std(u), 'AbsTol', 1e-12);
% transient_cycles sets the number of discarded samples: 2 ceil(1.5 * 250 / 1) more draws
rng(5); bandlimited_noise_gen(500, 250, 1, 40, 2, 1.5); after = rand;
rng(5); randn(500 + 2 * 375, 1); expected = rand;
tc.verifyEqual(after, expected);
end

function test_bad_input(tc)
tc.verifyError(@() bandlimited_noise_gen(1, 100, 5, 10), 'bandlimited_noise_gen:num_samples');
tc.verifyError(@() bandlimited_noise_gen(10.5, 100, 5, 10), 'bandlimited_noise_gen:num_samples');
bands = [0 10; 10 5; 5 50; 5 5];
for i = 1 : size(bands, 1)
    tc.verifyError(@() bandlimited_noise_gen(100, 100, bands(i, 1), bands(i, 2)), 'bandlimited_noise_gen:band');
end
end
