function [CosTheta, U, V] = subspace_principal_angles(A, B)
% subspace_principal_angles - Principal angles (cosines) and principal vectors between two column subspaces.
%
%   The principal angles 0 <= theta_1 <= ... <= theta_q <= pi/2 between the
%   column spaces of A and B (q = n2) are defined recursively: cos(theta_k)
%   is the largest u'*v over unit vectors u in col(A) and v in col(B)
%   orthogonal to the previous principal vectors. They are computed with the
%   method of Bjorck and Golub: with orthonormal bases Qa and Qb of the two
%   subspaces (economy QR), the singular values of Qa'*Qb are the cosines
%   of the principal angles and its singular vectors Y and Z give the
%   principal vectors U = Qa*Y and V = Qb*Z. A typical use is comparing the
%   signal subspaces (e.g. ECG or EEG mixing matrices) estimated from two
%   recordings or by two methods: all cosines near 1 mean the same subspace.
%
% Syntax:
%   [CosTheta, U, V] = subspace_principal_angles(A, B)
%
% Inputs:
%   A: Matrix whose columns span the first subspace (m x n1, full column
%       rank).
%   B: Matrix whose columns span the second subspace (m x n2, full column
%       rank, n2 <= n1).
%   A single direction is an m x 1 column (a row vector is a 1 x n matrix).
%
% Outputs:
%   CosTheta: Cosines of the principal angles between the two subspaces, in
%       descending order (n2 x 1). The principal angles are acos(CosTheta).
%   U: Principal vectors of the first subspace (m x n1, orthonormal columns);
%       the first n2 columns pair with the columns of V.
%   V: Principal vectors of the second subspace (m x n2, orthonormal columns).
%
% Notes:
%   - The cosines are clamped to [-1, 1] against rounding.
%   - The bases come from QR without pivoting: for a rank-deficient A or B
%     they include arbitrary directions and the angles are meaningless.
%   - Principal vectors are defined up to a sign (per pair).
%   - The cosines of small angles are inaccurate (the cosine is flat near
%     zero); angles below about 1e-8 rad are returned as 0.
%
% References:
%   A. Bjorck and G. H. Golub, "Numerical methods for computing angles
%   between linear subspaces," Mathematics of Computation, vol. 27,
%   no. 123, pp. 579-594, 1973, doi:10.1090/S0025-5718-1973-0348991-3.
%   G. H. Golub and C. F. Van Loan, Matrix Computations, 3rd ed. Baltimore,
%   MD: Johns Hopkins University Press, 1996, Section 12.4.3, p. 603.
%
% Revision History:
%   2022: First release.
%   2023: Renamed from deprecated version SubspaceAngles().
%   2026 (v5.1.0): Python fixed to read a 1-D array as one column vector;
%       results unchanged here.
%
% Authors:
%   Reza Sameni, 2020-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check input sizes
if size(A, 1) ~= size(B, 1)
    error('Column space size mismatch; A and B should have the same number of rows');
end

if size(A, 2) < size(B, 2)
    error('Number of columns of B should not exceed the number of columns of A');
end

% Orthonormal bases of the two column spaces
[Qa, ~] = qr(A, 0);
[Qb, ~] = qr(B, 0);

% The singular values of Qa'*Qb are the cosines of the principal angles
C = Qa' * Qb;

[Y, S, Z] = svd(C);

% Clamp to [-1, 1] against rounding
S = min(diag(S), 1);
CosTheta = max(S, -1);

% Principal vectors: the singular vectors expressed in the original space
U = Qa * Y;
V = Qb * Z;
