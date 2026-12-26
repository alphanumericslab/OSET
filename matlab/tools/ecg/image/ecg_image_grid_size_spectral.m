function [periods_x, periods_y] = ecg_image_grid_size_spectral(img, num_tiles, num_patches, min_prominence, window_sigma, average, blur_fraction, k_sigma)
% ecg_image_grid_size_spectral - Candidate grid sizes of an ECG image from the average spectrum of its patches.
%
%   A periodic grid gives spectral peaks at its repetition frequency and at
%   the harmonics. The power spectra (two-dimensional DFT) of
%   Gaussian-windowed random patches are averaged, so that the peaks of the
%   grid, present in all the patches, remain, while the ECG traces and the
%   text, which change from one patch to another, are attenuated. The
%   average spectrum is reduced to its mean over each frequency axis, in dB,
%   and the peaks of the two marginal spectra, refined by parabolic
%   interpolation, give the candidate horizontal and vertical periods.
%
% Syntax:
%   [periods_x, periods_y] = ecg_image_grid_size_spectral(img)
%   [periods_x, periods_y] = ecg_image_grid_size_spectral(img, num_tiles, num_patches, min_prominence, window_sigma, average, blur_fraction, k_sigma)
%
% Inputs:
%   img: ECG image, rows x columns (gray levels) or rows x columns x 3
%       (RGB), of any numeric type, dark lines on a bright background, with
%       the grid parallel to the image borders.
%   num_tiles (optional): The patches are 1/num_tiles of the image in each
%       direction. Default 5.
%   num_patches (optional): Number of random patches. Default 100.
%   min_prominence (optional): Minimum prominence of a spectral peak in dB.
%       Default 1.
%   window_sigma (optional): Standard deviation of the Gaussian window, as
%       a fraction of the patch size in each direction; NaN: no window.
%       Default 0.3.
%   average (optional): 'median' or 'mean', the average of the spectra over
%       the patches. Default 'median', robust to the patches with text or
%       traces.
%   blur_fraction (optional): Standard deviation of the Gaussian blur that
%       estimates the shadows of the page, as a fraction of the mean of the
%       image height and width; NaN: no shadow removal. Default 0.1.
%   k_sigma (optional): Soft saturation level of the density, in standard
%       deviations; NaN: no saturation. Default 0.7. [] takes the default
%       of any optional input.
%
% Outputs:
%   periods_x: Candidate distances between the vertical grid lines in
%       pixels (along the columns, the time axis), by decreasing prominence
%       (row vector); empty if the spectrum has no peak.
%   periods_y: Candidate distances between the horizontal grid lines in
%       pixels (along the rows, the amplitude axis), by decreasing
%       prominence (row vector).
%
% Notes:
%   - The patches are drawn with randi: seed the generator with rng for
%     reproducible results (the same patches as Python after the same
%     seed). The candidates include the harmonics (integer fractions) of
%     the coarse grid, one of which is the fine grid: identify them with
%     the image resolution or ecg_image_grid_size_paper. The frequency
%     resolution is one cycle per patch, so periods longer than about a
%     third of the patch are not resolved.
%   - Python takes None where MATLAB takes NaN (no window, no shadow
%     removal, no saturation).
%   - Errors: identifier ecg_image_grid_size_spectral:<tag> for average,
%     min_prominence and window_sigma out of range; ecg_image:<tag> for an
%     image that is constant (constant), not two-dimensional (input), with
%     NaN (nan) or too small for the patches (size), and for num_tiles,
%     num_patches (patches), blur_fraction and k_sigma out of range.
%
% Example:
%   rng(0);
%   [periods_x, periods_y] = ecg_image_grid_size_spectral(img);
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
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the first
%       output is the horizontal period and the second the vertical one
%       (they were swapped); gray-level and RGB images are processed with
%       the same polarity (they had opposite polarities); subpixel periods
%       by parabolic interpolation of the spectral peaks; the edge
%       detection option and the patches of variable size are dropped.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(num_tiles), num_tiles = 5; end
if nargin < 3 || isempty(num_patches), num_patches = 100; end
if nargin < 4 || isempty(min_prominence), min_prominence = 1; end
if nargin < 5 || isempty(window_sigma), window_sigma = 0.3; end
if nargin < 6 || isempty(average), average = 'median'; end
if nargin < 7 || isempty(blur_fraction), blur_fraction = 0.1; end
if nargin < 8 || isempty(k_sigma), k_sigma = 0.7; end
if ~((ischar(average) || isstring(average)) && any(strcmp(average, {'median', 'mean'})))
    error('ecg_image_grid_size_spectral:average', 'average must be ''median'' or ''mean''');
end
if ~(isscalar(min_prominence) && min_prominence >= 0)
    error('ecg_image_grid_size_spectral:min_prominence', 'min_prominence must be nonnegative (dB)');
end
if ~isnan(window_sigma) && ~(isscalar(window_sigma) && window_sigma > 0)
    error('ecg_image_grid_size_spectral:window_sigma', 'window_sigma must be positive');
end
ink = ecg_image_flatten_background(img, blur_fraction, k_sigma);
patches = ecg_image_random_patches(ink, num_tiles, num_patches);
[rows, cols] = size(patches{1});
spectra = zeros(rows, cols, numel(patches));
for m = 1 : numel(patches)
    % Remove the mean and taper the patch, against leakage over the grid peaks
    patch = patches{m} - mean(patches{m}(:));
    if ~isnan(window_sigma)
        w_rows = exp(-0.5*(((0 : rows - 1) - (rows - 1)/2)/(window_sigma*rows)).^2);
        w_cols = exp(-0.5*(((0 : cols - 1) - (cols - 1)/2)/(window_sigma*cols)).^2);
        patch = patch.*(w_rows(:)*w_cols);
    end
    spectra(:, :, m) = abs(fft2(patch)).^2/numel(patch);
end

% The grid is in all the patches, the traces and the text only in some
if strcmp(average, 'median')
    spectrum = median(spectra, 3);
else
    spectrum = mean(spectra, 3);
end

% Marginal spectra (dB) along the horizontal and vertical frequencies
spectrum_x = 10*log10(mean(spectrum, 1) + realmin);
spectrum_y = 10*log10(mean(spectrum, 2)' + realmin);
periods_x = periods(spectrum_x, min_prominence);
periods_y = periods(spectrum_y, min_prominence);
end

function p = periods(spectrum_db, min_prominence)
% Periods (pixels) of the peaks of a one-sided spectrum, by decreasing prominence

% Frequencies up to 0.5 cycles/pixel
half = spectrum_db(1 : floor(numel(spectrum_db)/2) + 1);
[peaks, prominences] = ecg_image_local_peaks(half);
keep = prominences >= min_prominence;
peaks = peaks(keep);
[~, order] = sort(-prominences(keep));
peaks = peaks(order);

% Parabolic interpolation of the peak, for a resolution finer than one DFT bin
a = half(peaks - 1);
b = half(peaks);
c = half(peaks + 1);
curvature = a - 2*b + c;
shift = zeros(1, numel(peaks));
ok = curvature < 0;
shift(ok) = 0.5*(a(ok) - c(ok))./curvature(ok);
p = numel(spectrum_db)./(peaks - 1 + shift);
end
