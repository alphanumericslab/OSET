function tests = test_resample_sliding_median
% Unit tests of resample_sliding_median (mirroring python/tests/unit/test_resample_sliding_median.py): a
% hand-computed case, the output grid, outliers and a gap in an irregularly sampled sinusoid, NaN samples, unsorted
% and repeated times, a uniform input, orientation and input validation.
tests = functiontests(localfunctions);
end

function test_hand_computed(tc)
[y, ty, count] = resample_sliding_median([1 2 50 3 4], [0 0.4 0.5 0.6 2], 1, 1.5);
tc.verifyEqual(y, [2.5 3 4]); tc.verifyEqual(ty, [0 1 2]); tc.verifyEqual(count, [4 3 1]);
% closed window: samples at exactly wlen / 2 are included
[y, ~, count] = resample_sliding_median([1 3 5], [0 1 2], 1, 2);
tc.verifyEqual(y, [2 3 4]); tc.verifyEqual(count, [2 3 2]);
% a window shorter than the grid interval: only the samples near the grid are used
[y, ~, count] = resample_sliding_median([1 9 3], [0 0.5 1], 1, 0.2);
tc.verifyEqual(y, [1 3]); tc.verifyEqual(count, [1 1]);
end

function test_grid(tc)
tx = [10 10.3 11 12.9 13];
[~, ty] = resample_sliding_median(ones(1, 5), tx, 0.5, 1);
tc.verifyEqual(ty, 10 + 0.5 * (0 : 6), 'AbsTol', 1e-12); tc.verifyEqual(ty(1), 10);
% the span is a multiple of dt up to rounding: the last grid point is kept
[~, ty] = resample_sliding_median([1 1], [0 0.3], 0.1, 0.1);
tc.verifyEqual(numel(ty), 4);
[~, ty] = resample_sliding_median([1 1], [0 0.29], 0.1, 0.1);
tc.verifyEqual(numel(ty), 3);
[y, ty, count] = resample_sliding_median(7, 3, 1, 1); % one sample
tc.verifyEqual([y ty count], [7 3 1]);
end

function test_closed_window_at_any_time_origin(tc)
% Decimal steps: the samples at exactly wlen / 2 are included whatever the origin of the times
x = 0 : 5;
for origin = [0 1 100 -100 86400 1.7e9]
    [y, ty, count] = resample_sliding_median(x, origin + 0.1 * x, 0.1, 0.2);
    tc.verifyEqual(y, [0.5 1 2 3 4 4.5]); tc.verifyEqual(count, [2 3 3 3 3 2]);
    tc.verifyEqual(numel(ty), 6); tc.verifyEqual(ty(1), origin);
    % repeated observations at the edge of a window all count
    [~, ~, count] = resample_sliding_median([x 9], origin + 0.1 * [x 3], 0.1, 0.2);
    tc.verifyEqual(count, [2 3 4 4 4 2]);
    % a sample outside the window by more than the resolution of the times is not included
    outside = 0.1 + 20 * eps(max(abs(origin), 1));
    [~, ~, count] = resample_sliding_median([1 2], [origin, origin + outside], 1, 0.2);
    tc.verifyEqual(count, 1);
    % nor is an output time beyond the last sample
    [~, ty] = resample_sliding_median([1 2], [origin, origin + 0.2 - (outside - 0.1)], 0.1, 0.2);
    tc.verifyEqual(numel(ty), 2);
end
end

function test_outliers_and_gap(tc)
rs = RandStream('mt19937ar', 'Seed', 9);
tx = sort(100 * rand(rs, 1, 2000));
x = sin(tx / 10);
x(1 : 50 : end) = 100; % isolated outliers
keep = tx < 40 | tx > 50;
[y, ty, count] = resample_sliding_median(x(keep), tx(keep), 0.5, 1);
gap = ty > 40.6 & ty < 49.4;
ok = isfinite(y);
tc.verifyTrue(all(isnan(y(gap))) && all(count(gap) == 0)); tc.verifyEqual(ok, count > 0);
tc.verifyLessThan(max(abs(y(ok) - sin(ty(ok) / 10))), 0.1); % no trace of the outliers
tc.verifyGreaterThan(mean(ok), 0.85);
end

function test_nan_unsorted_and_repeated_times(tc)
tx = [0 0.2 0.4 0.6 0.8 1 1.2];
x = [1 NaN 2 3 NaN 4 5];
[y, ty, count] = resample_sliding_median(x, tx, 0.6, 0.5);
tc.verifyEqual(y, [1 2.5 4.5]); tc.verifyEqual(count, [1 2 2]);
order = [5 1 7 3 6 2 4];
[y2, ty2, count2] = resample_sliding_median(x(order), tx(order), 0.6, 0.5);
tc.verifyEqual(y2, y); tc.verifyEqual(ty2, ty); tc.verifyEqual(count2, count);
% samples at the same instant all count
[y, ~, count] = resample_sliding_median([1 2 6 4], [0 0 0 1], 1, 0.5);
tc.verifyEqual(y, [2 4]); tc.verifyEqual(count, [3 1]);
% all the samples missing
[y, ty, count] = resample_sliding_median([NaN NaN], [0 1], 0.5, 1);
tc.verifyTrue(all(isnan(y))); tc.verifyEqual(numel(ty), 3); tc.verifyFalse(any(count));
end

function test_uniform_input_and_orientation(tc)
tx = (0 : 49) / 10;
x = cos(tx);
[y, ty, count] = resample_sliding_median(x, tx, 0.1, 0.05); % one sample per window: the input itself
tc.verifyEqual(y, x); tc.verifyEqual(ty, tx, 'AbsTol', 1e-12); tc.verifyTrue(all(count == 1));
[a1, a2, a3] = resample_sliding_median(x, tx, 0.25, 0.5);
[b1, b2, b3] = resample_sliding_median(x', tx, 0.25, 0.5);
tc.verifyEqual(b1, a1); tc.verifyEqual(b2, a2); tc.verifyEqual(b3, a3); tc.verifyTrue(isrow(b1));
end

function test_bad_input(tc)
x = ones(1, 5); tx = 0 : 4;
tc.verifyError(@() resample_sliding_median(x(1 : 4), tx, 1, 1), 'resample_sliding_median:size');
tc.verifyError(@() resample_sliding_median([], [], 1, 1), 'resample_sliding_median:size');
tc.verifyError(@() resample_sliding_median(x, [tx(1 : 4) NaN], 1, 1), 'resample_sliding_median:tx');
tc.verifyError(@() resample_sliding_median(x, [tx(1 : 4) Inf], 1, 1), 'resample_sliding_median:tx');
tc.verifyError(@() resample_sliding_median(x, tx, 0, 1), 'resample_sliding_median:window');
tc.verifyError(@() resample_sliding_median(x, tx, -1, 1), 'resample_sliding_median:window');
tc.verifyError(@() resample_sliding_median(x, tx, 1, 0), 'resample_sliding_median:window');
end
