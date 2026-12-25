function y = linear_warp(x, L)
% linear_warp - Linear time warping of vectors and matrices to arbitrary lengths.
%
%   Stretches or compresses a vector to L samples, or a matrix to a given
%   number of rows and columns, by uniform (linear) time warping: the input
%   samples are placed on a normalized time axis 0, 1/(M-1), ..., 1 and the
%   output is read on the axis 0, 1/(L-1), ..., 1 by linear interpolation
%   (vectors) or bilinear interpolation (matrices, both dimensions warped).
%   The first and last samples are kept and the waveform shape is preserved
%   up to the time scaling, e.g. to bring ECG beats or other quasi-periodic
%   segments of different lengths to a common length before averaging or
%   comparing them.
%
% Syntax:
%   y = linear_warp(x, L)
%
% Inputs:
%   x: Input vector (row or column) or matrix.
%   L: Output length (vector input), or output size [num_rows, num_columns]
%       (matrix input).
%
% Outputs:
%   y: Time-warped vector or matrix. For a vector input (row or column), y is a
%       1 x L row vector; for a matrix input, y is num_rows x num_columns.
%
% Notes:
%   The first and last samples of x are mapped to the first and last samples of y. A target
%   length (or size) of 1 has no such mapping and gives NaN; a single-sample input cannot be
%   interpolated and raises an error. Arrays with more than two dimensions raise an error.
%
% Example:
%   % Bring an ECG beat of 287 samples to 300 samples
%   beat = sin(pi * (0 : 286) / 286) .^ 3;
%   beat300 = linear_warp(beat, 300);
%
% Revision History:
%   2022: First release
%   2023: Renamed from deprecated version LinearWarp()
%   2026: Help: the method, the endpoint mapping and the degenerate cases
%
% Authors:
%   Reza Sameni, 2022-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isvector(x)
    % Time warping for vectors
    M = length(x);
    tx = (0 : M - 1) / (M - 1); % Time axis for the original signal
    ty = (0 : L - 1) / (L - 1); % Time axis for the desired output signal
    y = interp1(tx, x, ty); % Linear interpolation to warp the signal
elseif ismatrix(x)
    % Time warping for matrices
    M1 = size(x, 1); % Number of rows in the original matrix
    M2 = size(x, 2); % Number of columns in the original matrix
    
    % Interpretation of L in the matrix case
    num_rows = L(1); % Desired number of rows for the output matrix
    num_columns = L(2); % Desired number of columns for the output matrix
    
    [t1, t2] = meshgrid((0 : M2 - 1) / (M2 - 1), (0 : M1 - 1) / (M1 - 1)); % Time grid for the original matrix
    [ty1, ty2] = meshgrid((0 : num_columns - 1) / (num_columns - 1), (0 : num_rows - 1) / (num_rows - 1)); % Time grid for the desired output matrix
    y = interp2(t1, t2, x, ty1, ty2); % Bilinear interpolation to warp the matrix
else
    error('First input should be either a vector or a matrix');
end
