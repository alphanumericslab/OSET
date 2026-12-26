function patches = ecg_image_random_patches(ink, num_tiles, num_patches)
% ecg_image_random_patches - Patches of 1/num_tiles of the image height and width, at uniformly random positions.
%
%   The positions are drawn with randi, row then column for each patch
%   (seed the generator with rng for reproducible results).
%
% Syntax:
%   patches = ecg_image_random_patches(ink, num_tiles, num_patches)
%
% Inputs:
%   ink: rows x columns image.
%   num_tiles: The patches are 1/num_tiles of the image in each direction.
%   num_patches: Number of patches.
%
% Outputs:
%   patches: 1 x num_patches cell array of matrices.
%
% Revision History:
%   2026 (v5.1.0): First version (shared by the ECG image functions).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~(isscalar(num_tiles) && num_tiles >= 1 && num_tiles == fix(num_tiles) ...
        && isscalar(num_patches) && num_patches >= 1 && num_patches == fix(num_patches))
    error('ecg_image:patches', 'num_tiles and num_patches must be positive integers');
end
rows = floor(size(ink, 1)/num_tiles);
cols = floor(size(ink, 2)/num_tiles);
if min(rows, cols) < 8
    error('ecg_image:size', 'the image is too small for this number of tiles: a patch needs 8 x 8 pixels');
end
patches = cell(1, num_patches);
for k = 1 : num_patches
    i = randi(size(ink, 1) - rows + 1);
    j = randi(size(ink, 2) - cols + 1);
    patches{k} = ink(i : i + rows - 1, j : j + cols - 1);
end
end
