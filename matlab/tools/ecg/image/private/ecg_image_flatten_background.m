function ink = ecg_image_flatten_background(img, blur_fraction, k_sigma)
% ecg_image_flatten_background - Ink density of an ECG image without the shadows, softly saturated.
%
%   The background (paper and illumination) is estimated by a wide Gaussian
%   blur and divided out, and the density is softly saturated so that the
%   dark traces do not dominate the grid.
%
% Syntax:
%   ink = ecg_image_flatten_background(img, blur_fraction, k_sigma)
%
% Inputs:
%   img: ECG image, dark lines on a bright background.
%   blur_fraction: Standard deviation of the Gaussian blur, as a fraction
%       of the mean of the image height and width. [] or NaN: no shadow removal.
%   k_sigma: Saturation level, in standard deviations of the density. [] or
%       NaN: no saturation.
%
% Outputs:
%   ink: rows x columns ink density.
%
% Revision History:
%   2026 (v5.1.0): First version (shared by the ECG image functions).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

ink = ecg_image_ink_density(img, true);
if ~isempty(blur_fraction) && ~isnan(blur_fraction)
    if ~(isscalar(blur_fraction) && blur_fraction > 0)
        error('ecg_image:blur_fraction', 'blur_fraction must be positive');
    end
    paper = 1 - ink;

    % Separable Gaussian kernel of 2 ceil(2 sigma) + 1 samples, borders replicated
    sigma = blur_fraction*mean(size(paper));
    half = ceil(2*sigma);
    g = exp(-(-half : half).^2/(2*sigma^2));
    g = g/sum(g);
    padded = paper([ones(1, half), 1 : end, end*ones(1, half)], [ones(1, half), 1 : end, end*ones(1, half)]);
    background = conv2(g(:), g, padded, 'valid');
    paper = paper./max(background, eps);  % illumination is multiplicative
    ink = (max(paper(:)) - paper)/(max(paper(:)) - min(paper(:)));
end
if ~isempty(k_sigma) && ~isnan(k_sigma)
    if ~(isscalar(k_sigma) && k_sigma > 0)
        error('ecg_image:k_sigma', 'k_sigma must be positive');
    end
    ink = reshape(saturation_tanh(reshape(ink - mean(ink(:)), 1, []), k_sigma, 'ksigma'), size(ink));
end
end
