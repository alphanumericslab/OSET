function [S, R, e] = subspace_mapping(A, B, ITR, mode)
% subspace_mapping - Diagonal scaling and orthogonal rotation that map one matrix onto another.
%
%   Finds the diagonal scaling S and the orthogonal matrix R that minimize
%   the Frobenius norm
%
%       ||A - B*S*R||_F
%
%   e.g. to align two bases of the same signal subspace (the mixing matrices
%   or lead vectors of two recordings or two estimation methods), up to the
%   per-column scale and the rotation that separation methods leave
%   undetermined. The two factors are estimated alternately (block
%   coordinate descent), starting from S = I; each step can only decrease
%   the error:
%   1. Given S, R solves the orthogonal Procrustes problem between B*S and
%      A: with the SVD S*B'*A = U*Sigma*V', R = U*V'. For mode 'rotate'
%      ('reflect'), if det(R) has the wrong sign, the singular vector pair of
%      the smallest singular value is flipped (Kabsch/Umeyama), the closest
%      matrix with det(R) = +1 (-1).
%   2. Given R, ||A - B*S*R||_F = ||A*R' - B*S||_F decouples by column: the
%      least-squares scale of column i is s_i = b_i'*(A*R')_i / (b_i'*b_i).
%
% Syntax:
%   [S, R, e] = subspace_mapping(A, B)
%   [S, R, e] = subspace_mapping(A, B, ITR, mode)
%
% Inputs:
%   A, B: Matrices of equal size (m x n), e.g. n basis vectors of dimension m.
%   ITR: Number of alternating (rotation, scaling) iterations (default ([]): 1).
%   mode: Constraint on R: 'rotate' (det(R) = +1), 'reflect' (det(R) = -1)
%       or 'any' (det(R) = +/-1). Default ([]): 'any'.
%
% Outputs:
%   S: Diagonal scaling matrix (n x n).
%   R: Orthogonal matrix (n x n).
%   e: Frobenius norm of the final error, ||A - B*S*R||_F.
%
% Notes:
%   - The scales s_i are not constrained in sign, so B*S may itself include
%     reflections; the det constraint applies to R only.
%   - A column of B equal to zero gives a NaN scale.
%
% References:
%   P. H. Schonemann, "A generalized solution of the orthogonal Procrustes
%   problem," Psychometrika, vol. 31, no. 1, pp. 1-10, 1966, doi:10.1007/BF02289451.
%   S. Umeyama, "Least-squares estimation of transformation parameters
%   between two point patterns," IEEE Transactions on Pattern Analysis and
%   Machine Intelligence, vol. 13, no. 4, pp. 376-380, 1991, doi:10.1109/34.88573.
%   G. H. Golub and C. F. Van Loan, Matrix Computations, 3rd ed. Baltimore,
%   MD: Johns Hopkins University Press, 1996, Section 12.4.1 (rotation of
%   subspaces).
%
% Revision History:
%   2025: First release.
%   2026 (v5.1.0): Python fixed to read a 1-D array as one column vector;
%       results unchanged here.
%
% Authors:
%   Reza Sameni, 2025
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if size(A,1) ~= size(B,1) || size(A,2) ~= size(B,2)
    error('A and B must have the same size');
end
if nargin < 3 || isempty(ITR)
    ITR = 1;
end

if nargin < 4 || isempty(mode)
    mode = 'any';
end


% Alternating minimization, starting from no scaling
n = size(A,2);
S = eye(n);

for k = 1:ITR
    % Orthogonal Procrustes step for the current scaling
    [U, sigma, V] = svd(S * B' * A);
    R = U * V';
    switch mode
        case 'rotate'
            if det(R) < 0 % flip the singular vector of the smallest singular value
                [~, I] = min(diag(sigma));
                V(:, I) = -V(:, I);
                R = U * V';
            end
        case 'reflect'
            if det(R) > 0 % flip the singular vector of the smallest singular value
                [~, I] = min(diag(sigma));
                V(:, I) = -V(:, I);
                R = U * V';
            end
        case 'any'

        otherwise
            error('Undefined mode')
    end
    % Least-squares scaling of each column of B for the current rotation
    Num = B' * A * R';
    Den = B' * B;
    S = diag(diag(Num) ./ diag(Den));
end

e = norm(A - B * S * R, 'fro');
