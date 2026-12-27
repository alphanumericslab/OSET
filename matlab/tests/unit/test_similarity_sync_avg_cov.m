function tests = test_similarity_sync_avg_cov
% Unit tests of similarity_sync_avg_cov (mirroring python/tests/unit/test_similarity_sync_avg_cov.py): permuted,
% inverted and scaled components are matched (given and detected events), identical signals, the affine-invariant
% distance of a known pair, kappa, vectors, and input validation.
tests = functiontests(localfunctions);
end

function test_matches_permuted_components(tc)
[a, b, peaks, order] = similarity_test_components();
sims = {similarity_sync_avg_cov(a, b, 250, 71, peaks, peaks), ...
    similarity_sync_avg_cov(a, b, 250, 70, [], [], 250 / 220)}; % even width: 71; detected peaks
for k = 1 : 2
    sim = sims{k};
    tc.verifySize(sim, [3 3]);
    tc.verifyTrue(min(sim(:)) > 0 && max(sim(:)) <= 1);
    % b(i, :) is a(order(i), :): the largest entry of the column i is in the row order(i)
    [~, row] = max(sim, [], 1);
    tc.verifyEqual(row, order);
end
end

function test_identical_signals_and_scale_invariance(tc)
[a, ~, peaks] = similarity_test_components();
sim = similarity_sync_avg_cov(a, a, 250, 71, peaks, peaks);
tc.verifyEqual(diag(sim), ones(3, 1), 'AbsTol', 1e-9);
tc.verifyEqual(sim, sim', 'AbsTol', 1e-9);
tc.verifyLessThan(sim(1, 2), 0.5);
scaled = diag([-2, 5, 0.1]) * a + [3; 0; -1];
tc.verifyEqual(similarity_sync_avg_cov(a, scaled, 250, 71, peaks, peaks), sim, 'AbsTol', 1e-9);
% one channel against itself: no scale for the map, similarity 1
tc.verifyEqual(similarity_sync_avg_cov(a(1, :), a(1, :)', 250, 71, peaks, peaks), 1);
end

function test_known_distance_and_kappa(tc)
[a, b, peaks] = similarity_test_components();
x1 = a(1 : 2, :); x2 = b(1, :);
% distances from the definition: mean squared log of the eigenvalues of inv(C2) C1
delta = zeros(2, 1);
c2 = loaded_cov(x2, peaks);
for i = 1 : 2
    delta(i) = mean(log(real(eig(c2 \ loaded_cov(x1(i, :), peaks)))) .^ 2);
end
for kappa = [1, 2.5]
    sim = similarity_sync_avg_cov(x1, x2, 250, 31, peaks, peaks, [], [], kappa, 1e-2);
    tc.verifyEqual(sim, exp(-delta / (kappa * median(delta))), 'RelTol', 1e-8);
end
end

function c = loaded_cov(ch, peaks)
ch = (ch - mean(ch)) / std(ch);
c = cov(event_stacker(ch, peaks, 31));
c = c + 1e-2 * trace(c) / 31 * eye(31);
end

function test_duplicated_candidates(tc)
% two copies of a channel among the candidates: the median distance is zero, the other channel is not a match
[a, ~, peaks] = similarity_test_components();
tc.verifyEqual(similarity_sync_avg_cov(a(1, :), a([1 1 2], :), 250, 71, peaks, peaks), [1 1 0]);
% copies of another scale, sign and offset are equal up to round-off
scaled = [-3 * a(1, :) + 100; 0.1 * a(1, :); a(2, :)];
tc.verifyEqual(similarity_sync_avg_cov(a(1, :), scaled, 250, 71, peaks, peaks), [1 1 0]);
end

function test_identical_events_have_no_covariance(tc)
[a, ~, peaks] = similarity_test_components();
x = zeros(1, size(a, 2));
for p = peaks
    x(p - 20 : p + 20) = 0.5 - 0.5 * cos(2 * pi * (0 : 40) / 40);
end
for y = {x, 0.1 * x + 0.3, x + 1e6}
    tc.verifyError(@() similarity_sync_avg_cov(y{1}, a, 250, 41, peaks, peaks), 'similarity_sync_avg_cov:identical');
end
% any variation of the events above the rounding of the samples is compared
rs = RandStream('mt19937ar', 'Seed', 0);
y = x + 1e-6 * randn(rs, size(x));
tc.verifyEqual(similarity_sync_avg_cov(y, a(1, :), 250, 41, peaks, peaks), exp(-1), 'AbsTol', 1e-12);
end

function test_bad_input(tc)
[a, b, peaks] = similarity_test_components();
tc.verifyError(@() similarity_sync_avg_cov(a, b, 250, 71, peaks), 'similarity_sync_avg_cov:f0');
tc.verifyError(@() similarity_sync_avg_cov([a(1, :); ones(1, size(a, 2))], b, 250, 71, peaks, peaks), ...
    'similarity_sync_avg_cov:constant');
tc.verifyError(@() similarity_sync_avg_cov(a, b, 250, 71, peaks(1), peaks), 'similarity_sync_avg_cov:events');
tc.verifyError(@() similarity_sync_avg_cov(a, b, 250, 71, peaks, peaks, [], [], 0), 'similarity_sync_avg_cov:scale');
tc.verifyError(@() similarity_sync_avg_cov(a, b, 250, 71, peaks, peaks, [], [], 1, 0), 'similarity_sync_avg_cov:scale');
end
