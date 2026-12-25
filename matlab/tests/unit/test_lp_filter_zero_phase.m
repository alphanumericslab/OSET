function tests = test_lp_filter_zero_phase
% test_lp_filter_zero_phase - unit tests of lp_filter_zero_phase: DC is passed and the shape is kept, matrix rows
%   are filtered independently, and invalid cut-off frequencies are rejected.
tests = functiontests(localfunctions);
end

function test_dc_passes_and_shape(tc)
x = ones(2, 300);
tc.verifyEqual(lp_filter_zero_phase(x, 0.05), x, 'AbsTol', 1e-12);
end

function test_matrix_rows_filtered_independently(tc)
x = randn(3, 400);
y = lp_filter_zero_phase(x, 0.1);
tc.verifyEqual(y(2, :), lp_filter_zero_phase(x(2, :), 0.1), 'AbsTol', 1e-12);
end

function test_invalid_cutoff(tc)
tc.verifyError(@() lp_filter_zero_phase(zeros(1, 100), 1.0), ?MException);
end
