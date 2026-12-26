function [ang, theta_min, theta_max, theta_mean, theta_med] = column_subspace_angle(A, B)
% column_subspace_angle - Pairwise angles between the columns of two matrices, with summary statistics.
%
%   Computes the angle between every column a_i of A and every column b_j
%   of B, each column being taken as a direction in R^M:
%
%       ang(i, j) = acos( a_i'*b_j / (||a_i|| ||b_j||) )   (in degrees)
%
%   and returns the minimum, maximum, mean and median of these N1*N2 angles.
%   The angles lie in [0, 180] degrees and depend on the column signs
%   (antiparallel columns give 180). They are not the principal angles between the
%   subspaces spanned by A and B (see subspace_principal_angles); they
%   compare individual columns, e.g. the mixing vectors (lead-field
%   directions) of sources estimated by two separation methods.
%
% Syntax:
%   [ang, theta_min, theta_max, theta_mean, theta_med] = column_subspace_angle(A, B)
%
% Inputs:
%   A: Matrix with dimensions M x N1 (N1 column vectors).
%   B: Matrix with dimensions M x N2 (N2 column vectors).
%   A single direction is an M x 1 column (a row vector is a 1 x N matrix
%   of N one-dimensional columns).
%
% Outputs:
%   ang: Angles (in degrees) between the columns of A and the columns of B
%       (N1 x N2).
%   theta_min: Minimum of ang (degrees).
%   theta_max: Maximum of ang (degrees).
%   theta_mean: Mean of ang (degrees).
%   theta_med: Median of ang (degrees).
%
% Notes:
%   An all-zero column has no direction: its angles are NaN, and so are the
%   summary statistics.
%
% Revision History:
%   2015: First release.
%   2023: Renamed from deprecated version ColumnSubspaceAngle().
%   2026: The cosine is clamped to [-1, 1] (rounding gave complex angles for
%       parallel columns).
%   2026: An all-zero column gives NaN angles and NaN statistics, as in
%       Python (the clamp turned its NaN cosine into an angle of 0 degrees).
%   2026 (v5.1.0): Python fixed to read a 1-D array as one column vector;
%       results unchanged here.
%
% Authors:
%   Reza Sameni, 2015-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if(size(A, 1) ~= size(B, 1))
   error('A and B should have the same number of rows'); 
end

% Normalized inner product (cosine) of each pair of columns
ang = zeros(size(A, 2), size(B, 2));
for i = 1 : size(A, 2)
    for j = 1 : size(B, 2)
        c = A(:,i)'*B(:,j)/sqrt((A(:,i)'*A(:,i)) * (B(:,j)'*B(:,j)));
        if abs(c) > 1 % rounding can give |c| > 1 for (anti)parallel columns
            c = sign(c); % clamped to [-1, 1]; a NaN cosine (all-zero column) stays NaN
        end
        ang(i, j) = 180*acos(c) / pi; % degrees
    end
end

% Summary statistics over all column pairs
theta_min = min(ang(:), [], 'includenan'); % NaN with an all-zero column, as mean and median
theta_max = max(ang(:), [], 'includenan');
theta_mean = mean(ang(:));
theta_med = median(ang(:));
