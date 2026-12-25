function tests = test_baseline_sliding_window
% test_baseline_sliding_window - unit tests of baseline_sliding_window: a constant signal is its own baseline,
%   vector and matrix inputs agree, and an unknown approach returns zeros.
tests = functiontests(localfunctions);
end

function test_constant_signal_is_its_own_baseline(tc)
x = 3 * ones(1, 100);
tc.verifyEqual(baseline_sliding_window(x, 11, 'md'), x, 'AbsTol', 1e-12);
tc.verifyEqual(baseline_sliding_window(x, 11, 'mn'), x, 'AbsTol', 1e-12);
end

function test_vector_and_matrix_agree(tc)
x = randn(2, 120);
b = baseline_sliding_window(x, 15, 'md');
tc.verifyEqual(b(1, :), baseline_sliding_window(x(1, :), 15, 'md'));
end

function test_unknown_approach_is_an_error(tc)
tc.verifyError(@() baseline_sliding_window(ones(1, 20), 5, 'xx'), ?MException);
tc.verifyError(@() baseline_sliding_window_twice(ones(1, 20), 5, 5, 'xx'), ?MException);
end

function test_two_stage_half_window_is_floor(tc)
% item 99: each stage of baseline_sliding_window_twice is baseline_sliding_window (half window
% floor(L/2)): L samples for odd L (round gave L + 2), L + 1 for even L
rng(2);
x = randn(2, 200);
for L = [4 5 7 10]
    for approach = {'mn', 'md'}
        [b, b1] = baseline_sliding_window_twice(x, L, L + 3, approach{1});
        b1_ref = baseline_sliding_window(x, L, approach{1});
        tc.verifyEqual(b1, b1_ref, 'AbsTol', 1e-12);
        tc.verifyEqual(b, baseline_sliding_window(b1_ref, L + 3, approach{1}), 'AbsTol', 1e-12);
    end
end
imp = zeros(1, 41); imp(21) = 1;
[~, b1] = baseline_sliding_window_twice(imp, 5, 1, 'mn');
tc.verifyEqual(nnz(b1), 5);
end
