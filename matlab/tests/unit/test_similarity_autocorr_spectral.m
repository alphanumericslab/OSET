function tests = test_similarity_autocorr_spectral
% Unit tests of similarity_autocorr_spectral (mirroring python/tests/unit/test_similarity_autocorr_spectral.py):
% permuted, inverted and scaled components are matched in both modes; invariance to sign, scale, offset and delay;
% a known autocorrelation; sinusoids of equal and different frequencies; signals of different lengths; constant
% channels; and input validation.
tests = functiontests(localfunctions);
end

function test_matches_permuted_components(tc)
[a, b, ~, order] = similarity_test_components();
for mode = {'xcorr', 'spectral', 'SPECTRAL'}
    sim = similarity_autocorr_spectral(a, b, mode{1});
    tc.verifySize(sim, [3 3]);
    tc.verifyLessThanOrEqual(max(sim(:)), 1 + 1e-12);
    [~, row] = max(sim, [], 1);
    tc.verifyEqual(row, order);
end
end

function test_invariances(tc)
a = similarity_test_components();
a = a(:, 1 : 4000);
t = 0 : 999;
s = sin(2 * pi * t / 50) + 0.5 * sin(2 * pi * t / 20);
for mode = {'xcorr', 'spectral'}
    sim = similarity_autocorr_spectral(a, a, mode{1}, 0.1);
    tc.verifyEqual(diag(sim), ones(3, 1), 'AbsTol', 1e-9);
    tc.verifyEqual(sim, sim', 'AbsTol', 1e-12);
    % sign, scale and offset of each channel
    moved = diag([-2, 5, 0.1]) * a + [3; 0; -1];
    tc.verifyEqual(similarity_autocorr_spectral(a, moved, mode{1}, 0.1), sim, 'AbsTol', 1e-9);
    % a delay changes the autocorrelation of a periodic signal only through the ends of the record
    tc.verifyGreaterThan(similarity_autocorr_spectral(s, circshift(s, 13), mode{1}, 0.2), 0.999);
end
end

function test_known_autocorrelation(tc)
% x = [1 2 3], mean removed: [-1 0 1], lagged sums 2, 0, -1 at the lags 0, 1, 2
r = [-1 0 2 0 -1] / 2; r = r - mean(r);
y = [1 -1 1]; yc = y - mean(y);
e = yc * yc';
ry = [yc(1) * yc(3), yc(1) * yc(2) + yc(2) * yc(3), e, yc(1) * yc(2) + yc(2) * yc(3), yc(1) * yc(3)] / e;
ry = ry - mean(ry);
tc.verifyEqual(similarity_autocorr_spectral([1 2 3], y, 'xcorr', 0.7), r * ry' / norm(r) / norm(ry), 'AbsTol', 1e-12);
end

function test_sinusoids_and_lengths(tc)
t = 0 : 1999;
x1 = [sin(2 * pi * 0.05 * t); sin(2 * pi * 0.2 * t)];
x2 = cos(2 * pi * 0.05 * t(1 : 1500) + 1);
for mode = {'xcorr', 'spectral'}
    sim = similarity_autocorr_spectral(x1, x2', mode{1}, 0.2);
    tc.verifySize(sim, [2 1]);
    tc.verifyTrue(sim(1) > 0.99 && sim(2) < 0.2);
end
% spectral mode: the autocorrelation is cut to the nfft central lags
sim = similarity_autocorr_spectral(x1, x2, 'spectral', 0.5, 64);
tc.verifyGreaterThan(sim(1), 0.99);
end

function test_constant_channel_is_nan(tc)
[a, b] = similarity_test_components();
sim = similarity_autocorr_spectral([a(1, 1 : 500); ones(1, 500)], b(:, 1 : 500));
tc.verifyTrue(all(isfinite(sim(1, :))) && all(isnan(sim(2, :))));
end

function test_bad_input(tc)
x = randn(RandStream('mt19937ar', 'Seed', 0), 2, 100);
tc.verifyError(@() similarity_autocorr_spectral(x, x, 'psd'), 'similarity_autocorr_spectral:mode');
tc.verifyError(@() similarity_autocorr_spectral(x, x, 'xcorr', 0), 'similarity_autocorr_spectral:lag_fraction');
tc.verifyError(@() similarity_autocorr_spectral(x, x, 'xcorr', 1), 'similarity_autocorr_spectral:lag_fraction');
tc.verifyError(@() similarity_autocorr_spectral(x, x, 'spectral', 0.5, 0), 'similarity_autocorr_spectral:nfft');
tc.verifyError(@() similarity_autocorr_spectral(x, x, 'spectral', 0.5, 12.5), 'similarity_autocorr_spectral:nfft');
tc.verifyError(@() similarity_autocorr_spectral(1, x), 'similarity_autocorr_spectral:length');
end
