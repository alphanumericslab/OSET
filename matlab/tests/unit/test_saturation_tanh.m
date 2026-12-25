function tests = test_saturation_tanh
% test_saturation_tanh - unit tests of saturation_tanh: the shape is kept and the output bounded, vectors stay
%   vectors, the default mode is 'ksigma', the absolute mode validates its thresholds, and
%   unknown modes are rejected; channels with a zero saturation level return zeros (item 25).
tests = functiontests(localfunctions);
end

function test_shape_preserved_and_bounded(tc)
x = randn(3, 200);
y = saturation_tanh(x, 2);
tc.verifySize(y, size(x));
tc.verifyLessThanOrEqual(abs(y), 2 * std(x, [], 2) + 1e-12);
end

function test_vector_input(tc)
tc.verifySize(saturation_tanh(1 : 10, 3), [1 10]);
end

function test_default_mode_is_ksigma(tc)
x = randn(2, 50);
tc.verifyEqual(saturation_tanh(x, 3), saturation_tanh(x, 3, 'ksigma'));
end

function test_absolute_mode_validates_length(tc)
tc.verifyError(@() saturation_tanh(ones(3, 10), [1 2], 'absolute'), ?MException);
end

function test_unknown_mode(tc)
tc.verifyError(@() saturation_tanh(ones(1, 5), 1, 'bogus'), ?MException);
end

function test_zero_std_channel_returns_zeros(tc)
% item 25: a channel with a zero saturation level (constant in 'ksigma' mode, or a zero
% absolute threshold) returns zeros, the limit of alpha*tanh(x/alpha) as alpha -> 0+, instead
% of NaN; the other channels are bitwise those computed without the zero channel
rng(2);
others = randn(2, 100);
x = [zeros(1, 100); others(1, :); 3 * ones(1, 100); others(2, :)];
y = saturation_tanh(x, 3);
tc.verifyTrue(all(isfinite(y(:))));
tc.verifyEqual(y([1 3], :), zeros(2, 100));
tc.verifyEqual(y([2 4], :), saturation_tanh(others, 3));
y_abs = saturation_tanh(x, [0 1 0 2], 'absolute');
tc.verifyEqual(y_abs([1 3], :), zeros(2, 100));
tc.verifyEqual(y_abs([2 4], :), saturation_tanh(others, [1 2], 'absolute'));
tc.verifyEqual(saturation_tanh(zeros(1, 7), 8), zeros(1, 7));
end
