function tests = test_pica_normalization
% test_pica_normalization - Normalization of the PiCA matrices (matlab_issues item 212):
%   pica_matrices, pica_matrices_double_peaks and pica average their covariances over the
%   reference samples of each rhythm (A and B over NN1, AA over NN2; sample estimates of the
%   expectations of the PiCA definition), and legacy = true returns the former sums. Same tests in
%   python/tests/unit/test_pica_normalization.py.
tests = functiontests(localfunctions);
end

function [x, p1, p2] = mixture()
% 4-channel mixture of two pulse trains (periods 200 and 137 samples) and two chirps
n = 4000; p1 = zeros(1, n); p2 = p1; p1(50 : 200 : n) = 1; p2(30 : 137 : n) = 1; t = 0 : n - 1;
s = [conv(p1, hanning(31)', 'same'); conv(p2, hanning(21)', 'same'); sin(0.37*t.^1.1); cos(0.11*t.^1.2)];
x = [1 0.5 -0.3 0.2; 0.4 1 0.6 -0.5; -0.2 0.3 1 0.7; 0.6 -0.4 0.2 1] * s;
end

function [A, B, nn] = sums(x, peaks)
% Symmetrized lagged covariance and covariance sums on the pairs of find_in_phase_samples
[T0, T1] = find_in_phase_samples(peaks, phase_calculator(peaks));
A = x(:, T0) * x(:, T1)'; B = x(:, T0) * x(:, T0)';
A = (A + A') / 2; B = (B + B') / 2; nn = numel(T0);
end

function test_pica_matrices_are_sample_averages(tc)
[x, p1] = mixture();
[As, Bs, nn] = sums(x, p1);
[A, B] = pica_matrices(x, p1);
tc.verifyEqual(A, As / nn, 'RelTol', 1e-12);
tc.verifyEqual(B, Bs / nn, 'RelTol', 1e-12);
[A0, B0] = pica_matrices(x, p1, true); % legacy: the sums
tc.verifyEqual(A0, As, 'RelTol', 1e-12);
tc.verifyEqual(B0, Bs, 'RelTol', 1e-12);
tc.verifyError(@() pica_matrices(x, p1, 'yes'), 'pica_matrices:legacy');
end

function test_pica_matrices_double_peaks_own_sample_counts(tc)
[x, p1, p2] = mixture();
[As, Bs, nn1] = sums(x, p1);
[AAs, ~, nn2] = sums(x, p2);
tc.verifyNotEqual(nn1, nn2); % 3800 and 3863 reference samples
[A, AA, B] = pica_matrices_double_peaks(x, p1, p2);
tc.verifyEqual(A, As / nn1, 'RelTol', 1e-12);
tc.verifyEqual(B, Bs / nn1, 'RelTol', 1e-12);
tc.verifyEqual(AA, AAs / nn2, 'RelTol', 1e-12);
[A0, AA0, B0] = pica_matrices_double_peaks(x, p1, p2, true);
tc.verifyEqual(A0, As, 'RelTol', 1e-12);
tc.verifyEqual(AA0, AAs, 'RelTol', 1e-12);
tc.verifyEqual(B0, Bs, 'RelTol', 1e-12);
% A and B are those of pica_matrices, with and without legacy
for leg = [false true]
    [Am, Bm] = pica_matrices(x, p1, leg);
    [Ad, ~, Bd] = pica_matrices_double_peaks(x, p1, p2, leg);
    tc.verifyEqual(Ad, Am);
    tc.verifyEqual(Bd, Bm);
end
tc.verifyError(@() pica_matrices_double_peaks(x, p1, p2, [true false]), 'pica_matrices_double_peaks:legacy');
end

function test_no_reference_sample_gives_zero_matrices(tc)
% RR 10 and 270 samples in a 300-sample record: NN = 300 - 140 - 260 < 0
x = ones(2, 300); p = zeros(1, 300); p([10 20 290]) = 1;
[A, B] = pica_matrices(x, p);
[A2, AA, B2] = pica_matrices_double_peaks(x, p, p);
M = {A, B, A2, AA, B2};
for k = 1 : numel(M)
    tc.verifyEqual(M{k}, zeros(2));
end
end

function [A1, A2, B, n1, n2] = pica_sums(x, p1, p2)
[T0, T1] = synchronous_phase_samples(p1);
A1 = x(:, T0) * x(:, T1)'; B = x(:, T0) * x(:, T0)';
A1 = (A1 + A1') / 2; B = (B + B') / 2; n1 = numel(T0);
[T0, T1] = synchronous_phase_samples(p2);
A2 = x(:, T0) * x(:, T1)'; A2 = (A2 + A2') / 2; n2 = numel(T0);
end

function test_pica_mode_1_compares_averaged_periodicities(tc)
[x, p1, p2] = mixture();
[A1, A2, B, n1, n2] = pica_sums(x, p1, p2);
tc.verifyNotEqual(n1, n2);
[y, W] = pica(x, p1, p2, 1);
tc.verifyEqual(W, gevd_spd(A1 / n1 - A2 / n2, B / n1, true), 'RelTol', 1e-9, 'AbsTol', 1e-12);
% unit mean power over the reference samples of peaks1
T0 = synchronous_phase_samples(p1);
tc.verifyEqual(mean(y(:, T0).^2, 2), ones(4, 1), 'RelTol', 1e-9);
% legacy: the sums (the rhythms weighted by n1 and n2)
[~, W0] = pica(x, p1, p2, 1, true);
tc.verifyEqual(W0, gevd_spd(A1 - A2, B, true), 'RelTol', 1e-9, 'AbsTol', 1e-12);
end

function test_pica_mode_2_same_components_up_to_scale(tc)
% (A1/n1, A2/n2) has the generalized eigenvectors of (A1, A2): only the scale changes (the
% regularization floor of gevd_spd is relative; A2 is indefinite here, hence the tolerance)
[x, p1, p2] = mixture();
[A1, A2, B, n1] = pica_sums(x, p1, p2);
[~, W] = pica(x, p1, p2, 2);
Wg = gevd_spd(A1, A2, true);
Wg = Wg ./ sqrt(sum((Wg * (B / n1)) .* Wg, 2));
tc.verifyEqual(W, Wg, 'RelTol', 1e-6, 'AbsTol', 1e-9);
end
