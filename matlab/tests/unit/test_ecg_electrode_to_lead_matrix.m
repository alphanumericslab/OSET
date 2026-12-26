function tests = test_ecg_electrode_to_lead_matrix
% Unit tests of ecg_electrode_to_lead_matrix (mirroring python/tests/unit/test_ecg_electrode_to_lead_matrix.py):
% the lead definitions (Einthoven, Goldberger, Wilson), the lead subsets, the pseudo-inverse, and, on the 12-lead
% sample record ecg_0006, the consistency of the recorded leads with the matrix and the known effects of a
% simulated right arm / left arm electrode swap.
tests = functiontests(localfunctions);
end

function test_lead_definitions(tc)
[A, Ai] = ecg_electrode_to_lead_matrix();
tc.verifySize(A, [12 9]); tc.verifySize(Ai, [9 12]);
tc.verifyEqual(sum(A, 2), zeros(12, 1), 'AbsTol', 1e-12);
tc.verifyEqual(rank(A), 8);
tc.verifyEqual(A(2, :), A(1, :) + A(3, :)); % Einthoven: II = I + III
tc.verifyEqual(sum(A(4 : 6, :), 1), zeros(1, 9)); % Goldberger: aVR + aVL + aVF = 0
e = [1; 2; 4; 8; 16; 32; 64; 128; 256]; % RA, LA, LL, V1-V6
wct = 7 / 3;
tc.verifyEqual(A * e, [1; 3; 2; 1 - 3; 2 - 2.5; 4 - 1.5; [8; 16; 32; 64; 128; 256] - wct], 'AbsTol', 1e-12);
end

function test_subsets_and_pseudo_inverse(tc)
A = ecg_electrode_to_lead_matrix(12);
sets = {2, [1 2]; 3, 1 : 3; 6, 1 : 6; 8, [1 2 7 : 12]};
for i = 1 : size(sets, 1)
    [B, Bi] = ecg_electrode_to_lead_matrix(sets{i, 1});
    tc.verifyEqual(B, A(sets{i, 2}, 1 : size(B, 2)));
    tc.verifyEqual(Bi, pinv(B), 'AbsTol', 1e-12);
    % the leads give the electrode potentials relative to their average
    e = randn(RandStream('mt19937ar', 'Seed', i), size(B, 2), 5);
    tc.verifyEqual(Bi * B * e, e - mean(e, 1), 'AbsTol', 1e-12);
end
end

function test_bad_input(tc)
for n = {1, 4, 15, 12.5, '12'}
    tc.verifyError(@() ecg_electrode_to_lead_matrix(n{1}), 'ecg_electrode_to_lead_matrix:num_leads');
end
end

function test_real_record_and_simulated_swap(tc)
rec = load('ecg_0006.mat');
ecg = double(rec.data); % I, II, III, aVR, aVL, aVF, V1-V6 (ADC units)
[A, Ai] = ecg_electrode_to_lead_matrix(12);
% the recorded leads are in the range of A, up to the rounding of the stored integer samples
electrodes = Ai * ecg;
tc.verifyLessThanOrEqual(max(abs(A * electrodes - ecg), [], 'all'), 2);
% right arm / left arm swap: I is inverted, II and III and aVR and aVL are exchanged, aVF and V1-V6 are kept
swapped = A * electrodes([2 1 3 : 9], :);
clean = A * electrodes;
tc.verifyEqual(swapped(1, :), -clean(1, :), 'AbsTol', 1e-9);
tc.verifyEqual(swapped([2 3], :), clean([3 2], :), 'AbsTol', 1e-9);
tc.verifyEqual(swapped([4 5], :), clean([5 4], :), 'AbsTol', 1e-9);
tc.verifyEqual(swapped(6 : 12, :), clean(6 : 12, :), 'AbsTol', 1e-9);
% the eight independent leads rebuild the twelve
[~, A8i] = ecg_electrode_to_lead_matrix(8);
tc.verifyEqual(A * (A8i * clean([1 2 7 : 12], :)), clean, 'AbsTol', 1e-9);
end
