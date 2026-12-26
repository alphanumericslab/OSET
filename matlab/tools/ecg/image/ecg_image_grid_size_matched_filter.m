function [grid_sizes, prominences, sizes, power] = ecg_image_grid_size_matched_filter(img, min_size, max_size, num_tiles, num_patches, power_prctile, blur_fraction, k_sigma)
% ecg_image_grid_size_matched_filter - Candidate grid sizes of an ECG image from matched filters shaped as a grid square.
%
%   The ink density of random patches is filtered by zero-mean masks, each
%   the contour of a square of a given size. The output power is large
%   where the contour falls on the grid lines, so the mean power of the
%   strongest responses, as a function of the size, has local maxima at the
%   grid period and at its multiples. The contour is computed as the
%   difference of two box sums (a square minus the square inside it), which
%   makes the cost independent of the size.
%
% Syntax:
%   [grid_sizes, prominences, sizes, power] = ecg_image_grid_size_matched_filter(img)
%   [grid_sizes, prominences, sizes, power] = ecg_image_grid_size_matched_filter(img, min_size, max_size, num_tiles, num_patches, power_prctile, blur_fraction, k_sigma)
%
% Inputs:
%   img: ECG image, rows x columns (gray levels) or rows x columns x 3
%       (RGB), of any numeric type, dark lines on a bright background, with
%       a square grid parallel to the image borders.
%   min_size, max_size (optional): Smallest and largest grid sizes tested,
%       in pixels (2 <= min_size < max_size). Defaults 2 and 30.
%   num_tiles (optional): The patches are 1/num_tiles of the image in each
%       direction. Default 4.
%   num_patches (optional): Number of random patches. Default 16.
%   power_prctile (optional): Percentile of the output power of a patch
%       above which the power is averaged, 0 to 100. Default 95 (the
%       strongest 5 % of the responses).
%   blur_fraction (optional): Standard deviation of the Gaussian blur that
%       estimates the shadows of the page, as a fraction of the mean of the
%       image height and width; NaN: no shadow removal. Default 0.1.
%   k_sigma (optional): Soft saturation level of the density, in standard
%       deviations; NaN: no saturation. Default 0.7. [] takes the default
%       of any optional input.
%
% Outputs:
%   grid_sizes: Candidate grid sizes in pixels (integers, row vector), by
%       decreasing prominence; empty if the power has no local maximum.
%   prominences: Their prominences in dB (row vector).
%   sizes: All the sizes tested, in pixels (row vector).
%   power: Mean output power at these sizes, in dB (relative to the
%       unit-variance patches; row vector).
%
% Notes:
%   - The patches are drawn with randi: seed the generator with rng for
%     reproducible results (the same patches as Python after the same
%     seed). The sizes are integers, the same in both directions; for a
%     subpixel estimate of each direction use ecg_image_grid_size_spectral.
%     The candidates include the multiples of the grid period.
%   - Python takes None where MATLAB takes NaN (no shadow removal, no
%     saturation).
%   - Errors: identifier ecg_image_grid_size_matched_filter:<tag> for the
%     sizes (sizes) and power_prctile out of range, and when no patch has a
%     grid (blank); ecg_image:<tag> for an image that is constant
%     (constant), not two-dimensional (input), with NaN (nan) or too small
%     for the patches (size), and for num_tiles, num_patches (patches),
%     blur_fraction and k_sigma out of range.
%
% Example:
%   rng(0);
%   [grid_sizes, prominences, sizes, power] = ecg_image_grid_size_matched_filter(img);
%   plot(sizes, power); xlabel('size (pixels)'); ylabel('power (dB)');
%
% References:
%   Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA,
%       Sameni R. ECG-Image-Kit: a synthetic image generation toolbox to
%       facilitate deep learning-based electrocardiogram digitization.
%       Physiological Measurement, 2024; 45(5): 055019,
%       doi:10.1088/1361-6579/ad4954.
%
% Revision History:
%   2023: First release (ECG-Image-Kit)
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: no figure
%       is opened (one was always opened); gray-level and RGB images are
%       processed with the same polarity (they had opposite polarities);
%       the same masks, computed as differences of box sums.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(min_size), min_size = 2; end
if nargin < 3 || isempty(max_size), max_size = 30; end
if nargin < 4 || isempty(num_tiles), num_tiles = 4; end
if nargin < 5 || isempty(num_patches), num_patches = 16; end
if nargin < 6 || isempty(power_prctile), power_prctile = 95; end
if nargin < 7 || isempty(blur_fraction), blur_fraction = 0.1; end
if nargin < 8 || isempty(k_sigma), k_sigma = 0.7; end
if ~(isscalar(min_size) && isscalar(max_size) && min_size == fix(min_size) && max_size == fix(max_size) ...
        && 2 <= min_size && min_size < max_size)
    error('ecg_image_grid_size_matched_filter:sizes', ...
        'min_size and max_size must be integers with 2 <= min_size < max_size');
end
if ~(isscalar(power_prctile) && power_prctile >= 0 && power_prctile <= 100)
    error('ecg_image_grid_size_matched_filter:power_prctile', 'power_prctile must be between 0 and 100');
end
sizes = min_size : max_size;
ink = ecg_image_flatten_background(img, blur_fraction, k_sigma);
patches = ecg_image_random_patches(ink, num_tiles, num_patches);
power = zeros(0, numel(sizes));
for m = 1 : numel(patches)
    patch = patches{m};
    sd = std(patch(:), 1);
    if sd == 0
        continue  % blank patch
    end

    % Unit variance patches, so that they have equal weights in the average
    z = (patch - mean(patch(:)))/sd;
    row = zeros(1, numel(sizes));
    for k = 1 : numel(sizes)
        sz = sizes(k) + 1;  % opposite sides at a distance of size - 1 pixels

        % Contour of the square = full square minus the inner one, made zero-mean
        full = box_sum(z, sz);
        inner = box_sum(z, sz - 2);
        p = ((full - inner)/(4*sz - 4) - full/sz^2).^2;
        row(k) = 10*log10(mean(p(p >= np_percentile(p, power_prctile))) + realmin);
    end
    power(end + 1, :) = row; %#ok<AGROW>
end
if isempty(power)
    error('ecg_image_grid_size_matched_filter:blank', 'img has no patch with a grid');
end
power = mean(power, 1);

% Local maxima over the sizes: the grid period and its multiples
[peaks, prominences] = ecg_image_local_peaks(power);
[~, order] = sort(-prominences);  % stable: equal prominences keep the order of the sizes
grid_sizes = sizes(peaks(order));
prominences = prominences(order);
end

function s = box_sum(z, sz)
% Sum of z over sz x sz squares that start floor(sz/2) pixels before each pixel (zero outside z)
[rows, cols] = size(z);
c = zeros(rows + 1, cols + 1);
c(2 : end, 2 : end) = cumsum(cumsum(z, 1), 2);  % c(i + 1, j + 1): sum of z(1 : i, 1 : j)
half = floor(sz/2);
r0 = min(max((0 : rows - 1) - half, 0), rows) + 1;
r1 = min(max((0 : rows - 1) - half + sz, 0), rows) + 1;
c0 = min(max((0 : cols - 1) - half, 0), cols) + 1;
c1 = min(max((0 : cols - 1) - half + sz, 0), cols) + 1;
s = c(r1, c1) - c(r0, c1) - c(r1, c0) + c(r0, c0);
end
