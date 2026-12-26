function ink = ecg_image_ink_density(img, dark_foreground)
% ecg_image_ink_density - Gray-level image in [0, 1] in which the foreground (ink) is bright.
%
% Syntax:
%   ink = ecg_image_ink_density(img, dark_foreground)
%
% Inputs:
%   img: Gray-level (rows x columns) or RGB(A) (rows x columns x 3 or 4)
%       image, of any numeric type (the alpha channel is ignored).
%   dark_foreground: true for dark ink on a bright background.
%
% Outputs:
%   ink: rows x columns, 1 at the darkest (dark_foreground) or brightest
%       pixel of the image, 0 at the opposite.
%
% Revision History:
%   2026 (v5.1.0): First version (shared by the ECG image functions).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~(isnumeric(img) || islogical(img))
    error('ecg_image:input', 'img must be a gray-level or RGB(A) image');
end
x = double(img);
if ndims(x) == 3 && any(size(x, 3) == [3 4])
    x = 0.2989*x(:, :, 1) + 0.5870*x(:, :, 2) + 0.1140*x(:, :, 3);  % ITU-R BT.601 luma
end
if ~ismatrix(x) || isempty(x)
    error('ecg_image:input', 'img must be a gray-level or RGB(A) image');
end
if ~all(isfinite(x(:)))
    error('ecg_image:nan', 'img must not contain NaN or infinite values');
end
lowest = min(x(:));
span = max(x(:)) - lowest;
if span == 0
    error('ecg_image:constant', 'img is constant');
end

% Full gray scale, whatever the bit depth
ink = (x - lowest)/span;
if dark_foreground
    ink = 1 - ink;
end
end
