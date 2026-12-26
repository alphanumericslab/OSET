function [period_x, period_y] = ecg_image_grid_size_margdist(img, num_tiles, num_patches, max_clusters, middle, min_prominence, blur_fraction, k_sigma)
% ecg_image_grid_size_margdist - Grid size of an ECG image from the marginal distributions of the ink density.
%
%   In a patch of the image, the ink density averaged over the rows (or the
%   columns) has a peak at every vertical (or horizontal) grid line, while
%   the ECG traces and the text, which cross the rows and columns, are
%   averaged out. The distances between successive peaks are pooled over
%   random patches, the peaks are clustered by amplitude (one-dimensional
%   k-means, with the number of clusters that maximizes the
%   Calinski-Harabasz index), and the cluster with the most regular
%   distances (smallest coefficient of variation) is taken as the grid. The
%   estimate is the mean of the central part of its distances.
%
% Syntax:
%   [period_x, period_y] = ecg_image_grid_size_margdist(img)
%   [period_x, period_y] = ecg_image_grid_size_margdist(img, num_tiles, num_patches, max_clusters, middle, min_prominence, blur_fraction, k_sigma)
%
% Inputs:
%   img: ECG image, rows x columns (gray levels) or rows x columns x 3
%       (RGB), of any numeric type, dark lines on a bright background, with
%       the grid parallel to the image borders.
%   num_tiles (optional): The patches are 1/num_tiles of the image in each
%       direction. Default 4.
%   num_patches (optional): Number of random patches. Default 100.
%   max_clusters (optional): Maximum number of peak clusters; 1 disables
%       the clustering. Default 3 (coarse lines, fine lines and other
%       marks).
%   middle (optional): Central percentage of the distances that is
%       averaged, above 0 up to 100. Default 50 (the interquartile range).
%   min_prominence (optional): Minimum prominence of a line peak, as a
%       fraction of the 2nd to 98th percentile range of the profile.
%       Default 0.2, which rejects the noise between the lines.
%   blur_fraction (optional): Standard deviation of the Gaussian blur that
%       estimates the shadows of the page, as a fraction of the mean of the
%       image height and width; NaN: no shadow removal. Default 0.1.
%   k_sigma (optional): Soft saturation level of the density, in standard
%       deviations, which limits the weight of the dark traces; NaN: no
%       saturation. Default 0.7. [] takes the default of any optional
%       input.
%
% Outputs:
%   period_x: Distance between the vertical grid lines in pixels (along the
%       columns, the time axis); NaN if no line is found.
%   period_y: Distance between the horizontal grid lines in pixels (along
%       the rows, the amplitude axis); NaN if no line is found.
%
% Notes:
%   - The patches are drawn with randi: seed the generator with rng for
%     reproducible results (the same patches as Python after the same
%     seed). Where both grids are visible the estimate is normally the fine
%     grid; identify it with the image resolution or
%     ecg_image_grid_size_paper.
%   - Python takes None where MATLAB takes NaN (no shadow removal, no
%     saturation).
%   - Errors: identifier ecg_image_grid_size_margdist:<tag> for
%     max_clusters, middle and min_prominence out of range; ecg_image:<tag>
%     for an image that is constant (constant), not two-dimensional
%     (input), with NaN (nan) or too small for the patches (size), and for
%     num_tiles, num_patches (patches), blur_fraction and k_sigma out of
%     range.
%
% Example:
%   rng(0);
%   [period_x, period_y] = ecg_image_grid_size_margdist(img);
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
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: gray-level
%       and RGB images are processed with the same polarity (they had
%       opposite polarities); the first output is the horizontal period and
%       the second the vertical one (they were swapped); the minimum peak
%       prominence is relative to the range of the profile (the earlier
%       rule kept noise peaks); the clustering is a deterministic
%       one-dimensional k-means; the edge detection option and the plots
%       are dropped.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(num_tiles), num_tiles = 4; end
if nargin < 3 || isempty(num_patches), num_patches = 100; end
if nargin < 4 || isempty(max_clusters), max_clusters = 3; end
if nargin < 5 || isempty(middle), middle = 50; end
if nargin < 6 || isempty(min_prominence), min_prominence = 0.2; end
if nargin < 7 || isempty(blur_fraction), blur_fraction = 0.1; end
if nargin < 8 || isempty(k_sigma), k_sigma = 0.7; end
if ~(isscalar(max_clusters) && max_clusters >= 1 && max_clusters == fix(max_clusters))
    error('ecg_image_grid_size_margdist:max_clusters', 'max_clusters must be a positive integer');
end
if ~(isscalar(middle) && middle > 0 && middle <= 100)
    error('ecg_image_grid_size_margdist:middle', 'middle must be above 0 and at most 100 (percent)');
end
if ~(isscalar(min_prominence) && min_prominence >= 0)
    error('ecg_image_grid_size_margdist:min_prominence', 'min_prominence must be nonnegative');
end

% Even background, so that the line contrast is the same over the page
ink = ecg_image_flatten_background(img, blur_fraction, k_sigma);
patches = ecg_image_random_patches(ink, num_tiles, num_patches);

% Average over the rows for the vertical lines, and over the columns for the horizontal lines
profiles_x = cellfun(@(p) mean(p, 1), patches, 'UniformOutput', false);
profiles_y = cellfun(@(p) mean(p, 2)', patches, 'UniformOutput', false);
period_x = spacing(profiles_x, max_clusters, middle, min_prominence);
period_y = spacing(profiles_y, max_clusters, middle, min_prominence);
end

function period = spacing(profiles, max_clusters, middle, min_prominence)
% Typical distance between the line peaks of the marginal profiles (NaN if none)
amps = zeros(1, 0);
gaps = zeros(1, 0);
for m = 1 : numel(profiles)
    v = profiles{m};

    % Peaks above the noise between the lines, relative to the contrast of this patch
    range = np_percentile(v, [2 98]);
    [loc, prom] = ecg_image_local_peaks(v);
    loc = loc(prom >= min_prominence*(range(2) - range(1)));

    % Each distance is paired with the amplitude of its second line
    amps = [amps, v(loc(2 : end))]; %#ok<AGROW>
    gaps = [gaps, diff(loc)]; %#ok<AGROW>
end
if isempty(gaps)
    period = NaN;
    return
end

% Separate coarse lines, fine lines and residual traces by their amplitude
labels = best_clusters(amps, max_clusters);

% The grid lines are the cluster with the most regular spacing (single gaps are not evidence)
groups = {};
for c = unique(labels)
    g = gaps(labels == c);
    if numel(g) > 2
        groups{end + 1} = g; %#ok<AGROW>
    end
end
if isempty(groups)
    groups = {gaps};
end
cv = cellfun(@(g) std(g, 1)/mean(g), groups);
[~, k] = min(cv);
g = groups{k};

% Trimmed mean, against missed lines (double distances) and spurious ones
bounds = np_percentile(g, [50 - middle/2, 50 + middle/2]);
period = mean(g(g >= bounds(1) & g <= bounds(2)));
end

function labels = best_clusters(amp, max_clusters)
% Cluster labels of the peak amplitudes, with the Calinski-Harabasz choice of their number
best = -Inf;
labels = ones(1, numel(amp));
total = sum((amp - mean(amp)).^2);
for k = 2 : min(max_clusters, numel(unique(amp)) - 1)
    lab = kmeans_1d(amp, k);
    if isempty(lab)
        continue
    end
    within = 0;
    for c = 1 : k
        within = within + sum((amp(lab == c) - mean(amp(lab == c))).^2);
    end

    % Between-cluster over within-cluster variance, each per degree of freedom
    between_var = (total - within)/(k - 1);
    within_var = max(within/(numel(amp) - k), realmin);
    score = between_var/within_var;
    if score > best
        best = score;
        labels = lab;
    end
end
end

function labels = kmeans_1d(a, k)
% Labels of a one-dimensional k-means (Lloyd iterations from the means of k equal-count groups)
s = sort(a);
edges = floor((0 : k)*numel(a)/k + 0.5);
centers = nan(1, k);
for c = 1 : k
    if edges(c + 1) > edges(c)
        centers(c) = mean(s(edges(c) + 1 : edges(c + 1)));
    end
end
labels = zeros(1, numel(a));
for iter = 1 : 100
    if any(isnan(centers))
        labels = [];  % an empty cluster: no partition in k clusters
        return
    end
    [~, new] = min(abs(a(:) - centers), [], 2);  % ties go to the lower center
    new = new';
    if isequal(new, labels)
        break
    end
    labels = new;
    for c = 1 : k
        if any(labels == c)
            centers(c) = mean(a(labels == c));
        else
            centers(c) = NaN;
        end
    end
end
end
