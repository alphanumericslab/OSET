% example_warping_transform - Time-warping matrices: a fixed-length mapping and
%   a knot-point-preserving warping of a random walk.
%
% Revision History:
%   2023: First release (tools/generic/example_warping_transform)
%   2026: warping_transform replaces warping_transform_col (the same
%       function). Python twin: python/examples/generic/example_warping_transform.py
%   2026: Renamed from test_warping_transform (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Time-warping matrices: a fixed-length mapping and a knot-preserving warping of a random walk
% Time warping stretches or compresses a signal in time, for example to align beats of different
% lengths. `warping_transform` returns a linear warping matrix $M$ (output length x input length), so
% that the warped signal is $y = M x$:
%
% * given an input and an output length, it maps the whole interval (example 1);
% * given input and output knots, it maps each knot onto the corresponding output knot and
%   interpolates in between (example 2), so that chosen points (e.g. the R-peaks) stay aligned.
%
% What to look for: the warped random walk keeps its shape between the knots and passes through the
% knot values at the mapped positions (the printed values at the knots are equal).

clear
close all
clc

%% Example 1: fixed-length mapping
% A 57 x 50 matrix that maps a 50-sample signal onto 57 samples (quadratic interpolation).
in_len = 50;
out_len = 57;
interp_order = 2;
M1 = warping_transform(in_len, out_len, interp_order);
size_M1 = size(M1)

%% Example 2: knot-preserving warping of a random walk
% The knots at samples 1, 500 and 1000 of the input are mapped onto samples 1, 1100 and 2000 of the
% output: the first half of the walk is stretched by 2.2 and the second half by 1.8. The input and
% the warped walk are plotted against their own sample indexes, with the knots.
in_knots = [1, 500, 1000];
out_knots = [1, 1100, 2000];
interp_order = 2;
M = warping_transform(in_knots, out_knots, interp_order);

% Warp a random walk with the generated matrix
input_vector = cumsum(randn(1000, 1));
warped_vector = M * input_vector;
input_at_knots = input_vector(in_knots)'
warped_at_knots = warped_vector(out_knots)'

figure
subplot(211)
plot(input_vector);
hold on
plot(in_knots, input_vector(in_knots), 'kx', 'markersize', 18);
grid
legend('input', 'knots');
ylabel('Amplitude');
subplot(212)
plot(warped_vector, 'color', [0.85 0.325 0.098]);
hold on
plot(out_knots, warped_vector(out_knots), 'kx', 'markersize', 18);
grid
legend('warped', 'mapped knots');
xlabel('Sample');
ylabel('Amplitude');
