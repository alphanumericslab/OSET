function [A, B, ang] = random_mat_max_col_space_ang(angle, dim1, dim2, flag, varargin)
% random_mat_max_col_space_ang - Random matrix pair with a bounded principal angle between their column subspaces.
%
%   Generates random matrices A and B whose column subspaces have all their
%   principal angles below (flag = 0) or above (flag = 1) a given angle, by
%   rejection sampling: random pairs are drawn and their principal angles
%   computed (QR of both matrices, then SVD of Qa'*Qb, see
%   subspace_principal_angles) until the condition holds or Kmax trials
%   are used. Typical use: test pairs of mixing matrices (e.g. lead-field
%   subspaces) with a controlled overlap, for benchmarking subspace
%   estimation or source separation.
%   - flag = 0 (backward-compatible mode): A is dim1 x 3 standard normal and
%     B = R*A, where R scales the first dim1 - 3 coordinates by uniform
%     random factors in (0, 1) and rotates the last 3 coordinates with
%     rotation_matrix_3d by three angles uniform in [0, angle]. Pairs whose
%     largest principal angle exceeds angle are rejected.
%   - flag = 1 (general mode): A and B are independent dim1 x dim2 standard
%     normal matrices; pairs whose smallest principal angle is below angle
%     are rejected.
%
% Syntax:
%   [A, B, ang] = random_mat_max_col_space_ang(angle, dim1, dim2, flag)
%   [A, B, ang] = random_mat_max_col_space_ang(angle, dim1, dim2, flag, Kmax)
%
% Inputs:
%   angle: Angle bound (in degrees) between the column subspaces. flag = 0:
%       the largest principal angle does not exceed angle (maximum angle);
%       flag = 1: the smallest principal angle is at least angle (minimum
%       angle).
%   dim1: Number of rows of A and B (dim1 >= 3 for flag = 0).
%   dim2: Number of columns of A and B (used by flag = 1 only).
%   flag: Generation technique, 0 (backward-compatible mode, maximum angle)
%       or 1 (general mode, minimum angle); see above.
%   Kmax (optional): Maximum number of trials before giving up (default ([]):
%       10000).
%
% Outputs:
%   A: First matrix (dim1 x dim2; dim1 x 3 for flag = 0).
%   B: Second matrix (same size as A).
%   ang: Principal angles (in degrees) between the column subspaces of A and
%       B, in ascending order (column vector).
%
% Notes:
%   - If no pair satisfies the condition within Kmax trials, a warning is
%     issued and A, B and ang are empty. At least one trial is always made.
%   - For flag = 1, two dim2-dimensional subspaces of R^dim1 intersect when
%     2*dim2 > dim1 (smallest angle 0); any angle > 0 then fails. Large
%     minimum angles are rare for random subspaces and may need a large Kmax.
%   - Random numbers come from the global stream (randn, rand).
%
% Example:
%   % Two 2-dimensional subspaces of R^8 at least 60 degrees apart
%   rng(1);
%   [A, B, ang] = random_mat_max_col_space_ang(60, 8, 2, 1);
%
% Revision History:
%   2008: First release.
%   2023: Documented and renamed from deprecated version RandomMatrices.
%   2026: A pair found on the last allowed trial is returned (it was
%       discarded); error for an undefined flag and at least one trial for any
%       angle (the outputs were unassigned); help: flag = 1 enforces a minimum
%       angle, ang holds the principal angles.
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Number of iterations before giving up
if nargin > 4 && ~isempty(varargin{1})
    Kmax = varargin{1};
else
    Kmax = 10000; 
end

k = 0;
if flag == 0 % For backward compatibility; scales the first dim1-3 dimensions and rotates the last 3
    ang = [Inf, Inf, Inf]; % at least one trial
    while max(ang) > angle && k < Kmax
        A = randn(dim1, 3);
        phi_x = pi * angle * rand / 180;
        phi_y = pi * angle * rand / 180;
        phi_z = pi * angle * rand / 180;
        % Random scaling of the first dim1 - 3 coordinates and rotation of the last 3
        R = [diag(rand(dim1-3, 1)) * eye(dim1-3, dim1); zeros(3, dim1-3) rotation_matrix_3d(phi_x, phi_y, phi_z)];

        B = R * A;

        % Principal angles between the column spaces (clamped cosines)
        [Qa, ~] = qr(A, 0);
        [Qb, ~] = qr(B, 0);
        C = Qa' * Qb;
        [~, S, ~] = svd(C);
        S = min(diag(S), 1);
        S = max(S, -1);
        ang = acos(S) * 180 / pi;

        k = k + 1;
    end

elseif flag == 1 % General technique: independent Gaussian matrices
    ang = -[Inf, Inf, Inf]; % at least one trial
    while min(ang) < angle && k < Kmax
        A = randn(dim1, dim2);
        B = randn(dim1, dim2);

        % Principal angles between the column spaces (clamped cosines)
        [Qa, ~] = qr(A, 0);
        [Qb, ~] = qr(B, 0);
        C = Qa' * Qb;
        [~, S, ~] = svd(C);
        S = min(diag(S), 1);
        S = max(S, -1);
        ang = acos(S) * 180 / pi;

        k = k + 1;
    end

else
    error('Undefined flag');
end

if (flag == 0 && max(ang) > angle) || (flag == 1 && min(ang) < angle) % not found within Kmax trials
    A = [];
    B = [];
    ang = [];
    warning(['Giving up. Requested angle not within ', num2str(Kmax), ' iterations.']);
end
