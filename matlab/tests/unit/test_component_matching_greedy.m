function tests = test_component_matching_greedy
% Unit tests of component_matching_greedy (mirroring python/tests/unit/test_component_matching_greedy.py): a known
% permutation, the difference from the row-wise maximum and from the optimal assignment, rectangular matrices,
% equal similarities, negative and infinite values, the matching of separated components with
% similarity_autocorr_spectral, and input validation.
tests = functiontests(localfunctions);
end

function test_known_permutation(tc)
order = [3 1 4 2];
s = 0.1 * ones(4);
s(sub2ind([4 4], 1 : 4, order)) = [0.9 0.6 0.8 0.7];
[permutation, pairs] = component_matching_greedy(s);
I = eye(4);
tc.verifyEqual(permutation, I(order, :));
tc.verifyEqual(pairs, [1 3; 3 4; 4 2; 2 1]); % by decreasing similarity
% the permutation reorders the second set as the first
x2 = (1 : 4)' * ones(1, 3);
y = permutation * x2;
tc.verifyEqual(y(:, 1)', order);
end

function test_one_to_one_where_the_row_maximum_is_not(tc)
s = [0.9 0.8 0.1; 0.95 0.2 0.3; 0.1 0.2 0.7];
[~, row_max] = max(s, [], 2);
tc.verifyEqual(row_max', [1 1 3]); % column 1 twice, column 2 never
[permutation, pairs] = component_matching_greedy(s);
tc.verifyEqual(pairs, [2 1; 1 2; 3 3]);
tc.verifyEqual(sum(permutation, 1), ones(1, 3)); tc.verifyEqual(sum(permutation, 2), ones(3, 1));
end

function test_greedy_is_not_the_optimal_assignment(tc)
s = [1 0.9; 0.9 0];
[~, pairs] = component_matching_greedy(s);
tc.verifyEqual(pairs, [1 1; 2 2]); % total 1.0; the other assignment has the larger total 1.8
tc.verifyEqual(s(1, 1) + s(2, 2), 1);
end

function test_rectangular(tc)
[permutation, pairs] = component_matching_greedy([1 2 3; 4 9 6]);
tc.verifyEqual(pairs, [2 2; 1 3]); tc.verifyEqual(permutation, [0 0 1; 0 1 0]);
[permutation, pairs] = component_matching_greedy([1 2 3; 4 9 6]');
tc.verifyEqual(pairs, [2 2; 3 1]); tc.verifySize(permutation, [3 2]);
[permutation, pairs] = component_matching_greedy(zeros(0, 3));
tc.verifySize(permutation, [0 3]); tc.verifySize(pairs, [0 2]);
end

function test_ties_negative_and_infinite_values(tc)
% equal similarities: smallest row, then smallest column
[~, pairs] = component_matching_greedy(ones(3));
tc.verifyEqual(pairs, [1 1; 2 2; 3 3]);
[~, pairs] = component_matching_greedy([0.5 0.7 0.7; 0.7 0.1 0.7]);
tc.verifyEqual(pairs, [1 2; 2 1]);
[~, pairs] = component_matching_greedy([-3 -1; -2 -5]);
tc.verifyEqual(pairs, [1 2; 2 1]);
[permutation, pairs] = component_matching_greedy([-Inf -Inf; -Inf 1]);
tc.verifyEqual(pairs, [2 2; 1 1]); tc.verifyEqual(sum(permutation(:)), 2);
end

function test_matching_of_permuted_components(tc)
rs = RandStream('mt19937ar', 'Seed', 2);
poles = [0.95 0.5 -0.6 0];
a = zeros(4, 6000); b = zeros(4, 6000);
for k = 1 : 4
    a(k, :) = filter(1, [1 -poles(k)], randn(rs, 1, 6000));
end
order = [4 2 1 3];
for k = 1 : 4
    b(k, :) = -2 * filter(1, [1 -poles(order(k))], randn(rs, 1, 6000));
end
permutation = component_matching_greedy(similarity_autocorr_spectral(a, b));
[~, match] = max(permutation, [], 2);
[~, expected] = sort(order);
tc.verifyEqual(match', expected);
end

function test_bad_input(tc)
tc.verifyError(@() component_matching_greedy([1 NaN; 0 1]), 'component_matching_greedy:similarity');
tc.verifyError(@() component_matching_greedy(zeros(2, 2, 2)), 'component_matching_greedy:similarity');
tc.verifyError(@() component_matching_greedy('ab'), 'component_matching_greedy:similarity');
end
