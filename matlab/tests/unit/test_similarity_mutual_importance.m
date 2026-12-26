function tests = test_similarity_mutual_importance
% Unit tests of similarity_mutual_importance (mirroring python/tests/unit/test_similarity_mutual_importance.py):
% the product of the variance fractions, the exponential scale, equal channels, vectors, and input validation.
tests = functiontests(localfunctions);
end

function [x1, x2] = inputs()
x1 = [3 -3 3 -3; 1 -1 1 -1];                              % variances 12, 4/3: fractions 0.9, 0.1
x2 = [1 -1 1 -1 1 -1; 2 -2 2 -2 2 -2; 0 0 0 0 0 0];       % fractions 0.2, 0.8, 0
end

function test_linear_scale(tc)
[x1, x2] = inputs();
m = similarity_mutual_importance(x1, x2);
tc.verifyEqual(m, [0.9; 0.1] * [0.2 0.8 0], 'AbsTol', 1e-12);
tc.verifyEqual(sum(m(:)), 1, 'AbsTol', 1e-12);
% offsets and signs have no effect; the mode is case-insensitive
tc.verifyEqual(similarity_mutual_importance(5 - x1, x2, 'LINEAR-SCALE'), m, 'AbsTol', 1e-12);
end

function test_exp_scale(tc)
[x1, x2] = inputs();
m = [0.9; 0.1] * [0.2 0.8 0];
for kappa = [1, 0.25]
    e = exp(-(1 - m) / (kappa * (1 - median(m(:)))));
    expected = (e - min(e(:))) / (max(e(:)) - min(e(:)));
    out = similarity_mutual_importance(x1, x2, 'exp-scale', kappa);
    tc.verifyEqual(out, expected, 'AbsTol', 1e-12);
    tc.verifyTrue(min(out(:)) == 0 && max(out(:)) == 1);
end
end

function test_equal_channels_and_vectors(tc)
x = [1 -1 1; -1 1 -1];
tc.verifyEqual(similarity_mutual_importance(x, x), 0.25 * ones(2), 'AbsTol', 1e-12);
tc.verifyEqual(similarity_mutual_importance(x, x, 'exp-scale'), ones(2));
v = [1 2 4];
tc.verifyEqual(similarity_mutual_importance(v, v'), 1);
tc.verifyEqual(similarity_mutual_importance(v', v, 'exp-scale'), 1);
end

function test_bad_input(tc)
[x1, x2] = inputs();
tc.verifyError(@() similarity_mutual_importance(x1, x2, 'log'), 'similarity_mutual_importance:mode');
tc.verifyError(@() similarity_mutual_importance(x1, x2, 'exp-scale', 0), 'similarity_mutual_importance:kappa');
tc.verifyError(@() similarity_mutual_importance(x1, zeros(2, 5)), 'similarity_mutual_importance:constant');
tc.verifyError(@() similarity_mutual_importance(1, x2), 'similarity_mutual_importance:length');
end
