function [coarse, fine] = ecg_image_grid_size_paper(num_columns, paper_width_mm, coarse_mm, fine_mm)
% ecg_image_grid_size_paper - Grid size of an ECG image, in pixels, from the width of the paper.
%
%   On the standard ECG paper the coarse grid is 5 mm (0.2 s at 25 mm/s and
%   0.5 mV at 10 mm/mV) and the fine grid is 1 mm (40 ms and 0.1 mV). When
%   the image covers the full width of the paper, without cropping or
%   margins, the number of pixels per mm is the image width over the paper
%   width, which gives the two grid periods in pixels. It is the reference
%   against which the candidate periods of the image-based estimators
%   (ecg_image_grid_size_spectral, ecg_image_grid_size_matched_filter) are
%   identified as the coarse or the fine grid.
%
% Syntax:
%   [coarse, fine] = ecg_image_grid_size_paper(num_columns, paper_width_mm)
%   [coarse, fine] = ecg_image_grid_size_paper(num_columns, paper_width_mm, coarse_mm, fine_mm)
%
% Inputs:
%   num_columns: Width of the image in pixels (size(img, 2)).
%   paper_width_mm: Size of the paper along the image columns in mm: 279.4
%       for US letter and 297 for A4, in landscape.
%   coarse_mm (optional): Period of the coarse grid in mm. Default 5.
%   fine_mm (optional): Period of the fine grid in mm. Default 1. [] takes
%       the default of any optional input.
%
% Outputs:
%   coarse: Period of the coarse grid in pixels.
%   fine: Period of the fine grid in pixels.
%
% Notes:
%   - Error (identifier ecg_image_grid_size_paper:input): a size is not a
%     positive finite scalar.
%
% Example:
%   % A US letter page in landscape scanned at 254 dots per inch (10 pixels per mm)
%   [coarse, fine] = ecg_image_grid_size_paper(2794, 279.4)   % 50 and 10 pixels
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
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the paper
%       width is in mm only; the sizes of the coarse and fine grids in mm
%       are inputs.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(coarse_mm), coarse_mm = 5; end
if nargin < 4 || isempty(fine_mm), fine_mm = 1; end
sizes = {num_columns, paper_width_mm, coarse_mm, fine_mm};
for k = 1 : 4
    if ~(isnumeric(sizes{k}) && isscalar(sizes{k}) && isfinite(sizes{k}) && sizes{k} > 0)
        error('ecg_image_grid_size_paper:input', ...
            'the image width, the paper width and the grid sizes must be positive scalars');
    end
end

% Pixels per mm of an image that spans the whole paper width
pixels_per_mm = double(num_columns)/double(paper_width_mm);
coarse = double(coarse_mm)*pixels_per_mm;
fine = double(fine_mm)*pixels_per_mm;
end
