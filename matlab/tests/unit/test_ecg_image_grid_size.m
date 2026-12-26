function tests = test_ecg_image_grid_size
% Unit tests of the grid size estimators of ECG images (ecg_image_grid_size_margdist, _spectral, _matched_filter
% and _paper), mirroring python/tests/unit/test_ecg_image_grid_size.py: synthetic pages with a known grid,
% gray-level and RGB pages, unequal horizontal and vertical periods (which identify the axis of each output), with
% and without the coarse grid, the options, reproducibility with the seed, and input validation.
tests = functiontests(localfunctions);
end

function img = ecg_page(px, py, rgb, shadow, coarse)
% Page of 600 x 800 pixels (uint8): a fine grid of px x py pixels, a darker grid every five lines, three traces
% two pixels thick, a shadow (the left side is darker) and uniform noise
if nargin < 3, rgb = false; end
if nargin < 4, shadow = true; end
if nargin < 5, coarse = true; end
img = ones(600, 800);
img(:, 1 : px : end) = 0.75;
img(1 : py : end, :) = 0.75;
if coarse
    img(:, 1 : 5*px : end) = 0.55;
    img(1 : 5*py : end, :) = 0.55;
end
t = 0 : 799;
for row = [150 300 450]
    y = row - floor(60*exp(-(mod(t, 130) - 60).^2/18) + 12*exp(-(mod(t, 130) - 95).^2/90) + 0.5);
    for k = 0 : 1
        img(sub2ind(size(img), y + k + 1, t + 1)) = 0.05;
    end
end
if shadow
    img = img.*(0.6 + 0.4*t/800);
end
rng(0);
img = min(max(img + 0.07*(rand(600, 800) - 0.5), 0), 1);
img = uint8(floor(255*img + 0.5));
if rgb
    img = repmat(img, 1, 1, 3);
end
end

function test_margdist(tc)
% unequal periods identify the axis of each output: 8 pixels along the columns, 11 along the rows
for rgb = [false true]
    rng(1);
    [period_x, period_y] = ecg_image_grid_size_margdist(ecg_page(8, 11, rgb));
    tc.verifyEqual([period_x, period_y], [8 11], 'AbsTol', 0.3);
    for sz = [6 12 15]
        rng(1);
        [period_x, period_y] = ecg_image_grid_size_margdist(ecg_page(sz, sz, rgb));
        tc.verifyEqual([period_x, period_y], [sz sz], 'AbsTol', 0.3);
    end
end
end

function test_margdist_options(tc)
img = ecg_page(8, 11, false, false);
options = {{3, 40}, {4, 100, 1}, {4, 100, 3, 100}, {4, 100, 3, 50, 0.3}, {4, 50, 3, 50, 0.2, NaN, NaN}};
for k = 1 : numel(options)
    rng(2);
    [period_x, period_y] = ecg_image_grid_size_margdist(img, options{k}{:});
    tc.verifyEqual([period_x, period_y], [8 11], 'AbsTol', 0.3);
end
% a page without lines along the rows: no vertical period
lines = ones(240, 320);
lines(:, 1 : 8 : end) = 0;
rng(2);
[period_x, period_y] = ecg_image_grid_size_margdist(lines, [], [], [], [], [], NaN, NaN);
tc.verifyEqual(period_x, 8);
tc.verifyTrue(isnan(period_y));
end

function test_spectral(tc)
for rgb = [false true]
    rng(1);
    [periods_x, periods_y] = ecg_image_grid_size_spectral(ecg_page(8, 11, rgb));
    % the fine grid is among the most prominent candidates, with a subpixel accuracy
    tc.verifyLessThan(min(abs(periods_x(1 : min(6, end)) - 8)), 0.15);
    tc.verifyLessThan(min(abs(periods_y(1 : min(6, end)) - 11)), 0.15);
    % the other leading candidates are harmonics of the fine or of the coarse grid (40 and 55 pixels)
    ratio = 40./periods_x(1 : min(3, end));
    tc.verifyLessThan(max(abs(ratio - round(ratio))), 0.1);
    tc.verifySize(periods_x, [1 numel(periods_x)]);
    rng(1);
    [periods_x, periods_y] = ecg_image_grid_size_spectral(ecg_page(8, 11, rgb, true, false));
    tc.verifyLessThan(min(abs(periods_x(1 : min(3, end)) - 8)), 0.15);
    tc.verifyLessThan(min(abs(periods_y(1 : min(3, end)) - 11)), 0.15);
end
end

function test_spectral_options(tc)
img = ecg_page(8, 11);
options = {{4, 30}, {5, 60, 3}, {5, 60, 1, NaN}, {5, 60, 1, 0.3, 'mean'}, {5, 60, 1, 0.3, 'median', NaN, NaN}};
for k = 1 : numel(options)
    rng(3);
    [periods_x, periods_y] = ecg_image_grid_size_spectral(img, options{k}{:});
    tc.verifyLessThan(min(abs(periods_x - 8)), 0.2);
    tc.verifyLessThan(min(abs(periods_y - 11)), 0.2);
end
% a higher minimum prominence keeps fewer candidates
rng(3);
few = ecg_image_grid_size_spectral(img, [], [], 6);
rng(3);
many = ecg_image_grid_size_spectral(img, [], [], 0.5);
tc.verifyLessThan(numel(few), numel(many));
tc.verifyEqual(few, many(1 : numel(few)));
end

function test_matched_filter(tc)
for rgb = [false true]
    rng(1);
    [grid_sizes, prominences, sizes, power] = ecg_image_grid_size_matched_filter(ecg_page(9, 9, rgb));
    tc.verifyEqual(sizes, 2 : 30);
    tc.verifySize(power, size(sizes));
    tc.verifyTrue(all(diff(prominences) <= 0));
    tc.verifyEqual(numel(grid_sizes), numel(prominences));
    % the grid period and its multiples are the local maxima of the power
    tc.verifyEqual(grid_sizes(1), 9);
    tc.verifyTrue(all(ismember([9 18 27], grid_sizes)));
    rng(1);
    [grid_sizes, ~, sizes] = ecg_image_grid_size_matched_filter(ecg_page(12, 12, rgb), 5, 40, 3, 8, 90);
    tc.verifyEqual([grid_sizes(1), sizes(1), sizes(end)], [12 5 40]);
end
end

function test_reproducible_with_the_seed(tc)
img = ecg_page(8, 11);
rng(7); [ax, ay] = ecg_image_grid_size_spectral(img, [], 20);
rng(7); [bx, by] = ecg_image_grid_size_spectral(img, [], 20);
tc.verifyEqual(ax, bx); tc.verifyEqual(ay, by);
rng(7); [~, ~, ~, c] = ecg_image_grid_size_matched_filter(img, [], [], [], 4);
rng(7); [~, ~, ~, d] = ecg_image_grid_size_matched_filter(img, [], [], [], 4);
tc.verifyEqual(c, d);
end

function test_paper(tc)
[coarse, fine] = ecg_image_grid_size_paper(2794, 279.4);
tc.verifyEqual([coarse, fine], [50 10], 'RelTol', 1e-12);
[coarse, fine] = ecg_image_grid_size_paper(2200, 297, 10, 2);
tc.verifyEqual([coarse, fine], [2200/29.7, 2200/148.5], 'RelTol', 1e-12);
bad = {{0, 279.4}, {2794, -1}, {2794, 279.4, 0}, {2794, NaN}};
for k = 1 : numel(bad)
    tc.verifyError(@() ecg_image_grid_size_paper(bad{k}{:}), 'ecg_image_grid_size_paper:input');
end
end

function test_bad_inputs(tc)
img = ecg_page(8, 11);
funcs = {@ecg_image_grid_size_margdist, @ecg_image_grid_size_spectral, @ecg_image_grid_size_matched_filter};
nan_img = ones(100); nan_img(1 : 101 : end) = NaN;
for k = 1 : 3
    func = funcs{k};
    tc.verifyError(@() func(ones(100)), 'ecg_image:constant');
    tc.verifyError(@() func(ones(10, 10, 2)), 'ecg_image:input');
    tc.verifyError(@() func(img(1 : 20, 1 : 20)), 'ecg_image:size');
    tc.verifyError(@() func(nan_img), 'ecg_image:nan');
end
tc.verifyError(@() ecg_image_grid_size_margdist(img, 0), 'ecg_image:patches');
tc.verifyError(@() ecg_image_grid_size_margdist(img, [], [], [], [], [], -1), 'ecg_image:blur_fraction');
tc.verifyError(@() ecg_image_grid_size_margdist(img, [], [], [], [], [], [], 0), 'ecg_image:k_sigma');
tc.verifyError(@() ecg_image_grid_size_margdist(img, [], [], 0), 'ecg_image_grid_size_margdist:max_clusters');
tc.verifyError(@() ecg_image_grid_size_margdist(img, [], [], [], 0), 'ecg_image_grid_size_margdist:middle');
tc.verifyError(@() ecg_image_grid_size_margdist(img, [], [], [], [], -1), 'ecg_image_grid_size_margdist:min_prominence');
tc.verifyError(@() ecg_image_grid_size_spectral(img, [], [], [], [], 'MAX'), 'ecg_image_grid_size_spectral:average');
tc.verifyError(@() ecg_image_grid_size_spectral(img, [], [], [], 0), 'ecg_image_grid_size_spectral:window_sigma');
tc.verifyError(@() ecg_image_grid_size_matched_filter(img, 1, 30), 'ecg_image_grid_size_matched_filter:sizes');
tc.verifyError(@() ecg_image_grid_size_matched_filter(img, [], [], [], [], 101), ...
    'ecg_image_grid_size_matched_filter:power_prctile');
end
