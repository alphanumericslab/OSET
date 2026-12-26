function tests = test_ecg_image_to_sequence
% Unit tests of ecg_image_to_sequence (mirroring python/tests/unit/test_ecg_image_to_sequence.py): a trace with a
% known height in every column, with each smoothing method, both polarities, gray-level and RGB images, a noisy
% background, the trace of a real ECG (ecg_0001) drawn on a grid and recovered, and input validation.
tests = functiontests(localfunctions);
end

function [img, y] = trace_image()
t = 0 : 399;
y = floor(50 + 30*sin(t/25) + 0.5);  % height of the trace above the bottom row (pixels)
img = 255*ones(101, 400, 'uint8');
img(sub2ind(size(img), 101 - y, t + 1)) = 0;
end

function test_known_trace(tc)
[img, y] = trace_image();
methods = {'max_finder', 'moving_average', 'hor_smoothing', 'all_left_right_neighbors', 'combined_all_neighbors'};
for k = 1 : numel(methods)
    % a window of 3 pixels along the row covers up to 3 rows of a trace with a slope of 1.2 pixels per column
    tol = 1 + strcmp(methods{k}, 'hor_smoothing');
    data = ecg_image_to_sequence(img, methods{k});
    tc.verifySize(data, [1 400]);
    tc.verifyLessThanOrEqual(max(abs(data - y)), tol);
    % a bright trace on a dark background, and an RGB image
    tc.verifyEqual(ecg_image_to_sequence(255 - img, methods{k}, 3, false), data);
    tc.verifyEqual(ecg_image_to_sequence(repmat(img, 1, 1, 3), methods{k}), data);
    tc.verifyEqual(ecg_image_to_sequence(double(img)/255, methods{k}), data);
end
end

function test_default_and_exact_methods(tc)
[img, y] = trace_image();
tc.verifyEqual(ecg_image_to_sequence(img), ecg_image_to_sequence(img, 'moving_average', 3, true));
tc.verifyEqual(ecg_image_to_sequence(img, 'max_finder'), y);
% bottom and top rows are heights 0 and rows - 1
corners = 255*ones(5, 4, 'uint8');
corners(sub2ind([5 4], [5 4 2 1], 1 : 4)) = 0;
tc.verifyEqual(ecg_image_to_sequence(corners, 'max_finder'), [0 1 3 4]);
end

function test_smoothing_rejects_isolated_pixels(tc)
% background noise darker than a third of the trace in places, and isolated black pixels far from the trace
[img, y] = trace_image();
rng(4);
img = min(max(double(img) - 80*rand(101, 400), 0), 255);
img(6, 1 : 7 : end) = 0;
raw = ecg_image_to_sequence(img, 'max_finder');
smooth = ecg_image_to_sequence(img, 'moving_average', 3);
tc.verifyGreaterThan(max(abs(raw - y)), 20);  % the isolated pixels are taken for the trace
tc.verifyLessThanOrEqual(max(abs(smooth - y)), 1);
end

function test_real_ecg_on_a_grid(tc)
% 2 s of ecg_0001 (1000 Hz) drawn at 200 pixels/s on a page with a grid of 10 pixels, lighter than the trace
rec = load('ecg_0001.mat');
ecg = double(rec.data(1, 1 : 5 : 2000));
height = 20 + floor(150*(ecg - min(ecg))/(max(ecg) - min(ecg)) + 0.5);  % pixels above the bottom row
img = ones(191, 400);
img(:, 1 : 10 : end) = 0.8;
img(1 : 10 : end, :) = 0.8;
% vertical strokes join the successive samples, as a pen does
next = [height(2 : end), height(end)];
for k = 1 : 400
    img(191 - max(height(k), next(k)) : 191 - min(height(k), next(k)), k) = 0;
end
data = ecg_image_to_sequence(img, 'max_finder');
% the highest ink of the column: the larger of the sample and of the next one
tc.verifyEqual(data, max(height, next));
r = corrcoef(data, ecg); r2 = corrcoef(ecg_image_to_sequence(img), ecg);
tc.verifyGreaterThan(r(1, 2), 0.98);
tc.verifyGreaterThan(r2(1, 2), 0.98);
rng(0);
[period_x, period_y] = ecg_image_grid_size_margdist(img, [], [], [], [], [], NaN);
tc.verifyEqual([period_x, period_y], [10 10], 'AbsTol', 0.3);
end

function test_bad_inputs(tc)
img = trace_image();
tc.verifyError(@() ecg_image_to_sequence(img, 'median'), 'ecg_image_to_sequence:method');
for wlen = [0 2 2.5]
    tc.verifyError(@() ecg_image_to_sequence(img, 'moving_average', wlen), 'ecg_image_to_sequence:wlen');
end
tc.verifyError(@() ecg_image_to_sequence(zeros(10)), 'ecg_image:constant');
tc.verifyError(@() ecg_image_to_sequence(zeros(10, 10, 5)), 'ecg_image:input');
end
