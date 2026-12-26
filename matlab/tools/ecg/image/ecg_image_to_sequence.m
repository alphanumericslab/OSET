function data = ecg_image_to_sequence(img, method, wlen, dark_foreground)
% ecg_image_to_sequence - Time series of a trace drawn in an image: the row with the most ink in every column.
%
%   The ink density is smoothed over neighboring pixels, which favors the
%   rows that continue the trace of the adjacent columns over isolated dark
%   pixels, and the row of the maximum of each column is taken as the
%   amplitude of the trace at that column.
%
% Syntax:
%   data = ecg_image_to_sequence(img)
%   data = ecg_image_to_sequence(img, method, wlen, dark_foreground)
%
% Inputs:
%   img: Image of a single trace, rows x columns (gray levels) or
%       rows x columns x 3 (RGB), of any numeric type, with the grid
%       removed or lighter than the trace.
%   method (optional): 'max_finder': no smoothing; 'moving_average'
%       (default): mean of a wlen x wlen square; 'hor_smoothing': mean of
%       wlen pixels of the row; 'all_left_right_neighbors': mean of the
%       pixel and its six neighbors of the left and right columns;
%       'combined_all_neighbors': the minimum of the three-pixel means
%       along the row and the two diagonals.
%   wlen (optional): Window of 'moving_average' and 'hor_smoothing' in
%       pixels, an odd number. Default 3.
%   dark_foreground (optional): true (default) for a dark trace on a bright
%       background, false for a bright trace on a dark background. [] takes
%       the default of any optional input.
%
% Outputs:
%   data: Height of the trace above the bottom row of the image, in pixels
%       (0 at the bottom row), a 1 x columns row vector. Divide by the
%       number of pixels per mV (and the column index by the number of
%       pixels per second, see the ecg_image_grid_size_* functions) for
%       physical units.
%
% Notes:
%   - Every column gives a value, also where the trace is missing. Where
%     the trace is steep and covers many rows of a column, the first
%     (highest) of the rows with the largest density is returned.
%   - Errors: identifier ecg_image_to_sequence:<tag> for an unknown method
%     (method) and an even or nonpositive window (wlen); ecg_image:<tag>
%     for an image that is constant (constant), not two-dimensional (input)
%     or with NaN (nan).
%
% Example:
%   % A dark trace that rises from the bottom row of a 5 x 4 image
%   img = 255*ones(5, 4, 'uint8');
%   img(sub2ind([5 4], [5 4 2 1], 1 : 4)) = 0;
%   ecg_image_to_sequence(img, 'max_finder')   % 0 1 3 4
%
% References:
%   Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA,
%       Sameni R. ECG-Image-Kit: a synthetic image generation toolbox to
%       facilitate deep learning-based electrocardiogram digitization.
%       Physiological Measurement, 2024; 45(5): 055019,
%       doi:10.1088/1361-6579/ad4954.
%
% Revision History:
%   2022: First release (ECG-Image-Kit)
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the plots
%       are dropped; the image borders are replicated in the smoothing.
%
% Authors:
%   Reza Sameni, 2022-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(method), method = 'moving_average'; end
if nargin < 3 || isempty(wlen), wlen = 3; end
if nargin < 4 || isempty(dark_foreground), dark_foreground = true; end
methods = {'max_finder', 'moving_average', 'hor_smoothing', 'all_left_right_neighbors', 'combined_all_neighbors'};
if ~((ischar(method) || isstring(method)) && any(strcmp(method, methods)))
    error('ecg_image_to_sequence:method', 'method must be one of (%s)', strjoin(methods, ', '));
end
if ~(isscalar(wlen) && wlen >= 1 && wlen == fix(wlen) && mod(wlen, 2) == 1)
    error('ecg_image_to_sequence:wlen', 'wlen must be a positive odd integer (pixels)');
end
ink = ecg_image_ink_density(img, dark_foreground);

switch char(method)
    case 'moving_average'
        ink = smooth(ink, ones(wlen, wlen));
    case 'hor_smoothing'
        ink = smooth(ink, ones(1, wlen));
    case 'all_left_right_neighbors'
        ink = smooth(ink, [1 0 1; 1 1 1; 1 0 1]);
    case 'combined_all_neighbors'
        ink = min(min(smooth(ink, [1 1 1]), smooth(ink, eye(3))), smooth(ink, flipud(eye(3))));
end

% Row with the most ink, converted to a height (rows are counted from the top)
[~, row] = max(ink, [], 1);
data = size(ink, 1) - row;
end

function out = smooth(ink, kernel)
% Weighted mean of the neighbors of each pixel (kernel of odd sizes; the borders are replicated)
[rows, cols] = size(ink);
hr = floor(size(kernel, 1)/2);
hc = floor(size(kernel, 2)/2);
padded = ink([ones(1, hr), 1 : rows, rows*ones(1, hr)], [ones(1, hc), 1 : cols, cols*ones(1, hc)]);
out = zeros(rows, cols);
for i = 1 : size(kernel, 1)
    for j = 1 : size(kernel, 2)
        if kernel(i, j) ~= 0
            out = out + kernel(i, j)*padded(i : i + rows - 1, j : j + cols - 1);
        end
    end
end
out = out/sum(kernel(:));
end
