function [Q, P] = polar_decomposition(A, varargin)
% polar_decomposition - Polar decomposition of a square (complex) matrix.
%
%   Factors A into a unitary matrix Q and a positive semidefinite Hermitian
%   matrix P:
%
%       A = Q*P   (right mode, P = (A'*A)^(1/2))
%       A = P*Q   (left mode,  P = (A*A')^(1/2))
%
%   the matrix analogue of z = exp(i*theta)*|z|. The factors are obtained
%   from the SVD A = U*S*V': Q = U*V' (the same in both modes) and
%   P = V*S*V' (right) or P = U*S*U' (left). Q is the unitary (for real A,
%   orthogonal) matrix nearest to A in the Frobenius norm, e.g. the pure
%   rotation/reflection part of a linear transformation between two sets of
%   leads, with P its stretching part.
%
% Syntax:
%   [Q, P] = polar_decomposition(A)
%   [Q, P] = polar_decomposition(A, mode)
%
% Inputs:
%   A: Square (real or complex) matrix (n x n).
%   mode (optional): 'right' (A = Q*P) or 'left' (A = P*Q). Default ([]):
%       'right'.
%
% Outputs:
%   Q: Unitary matrix (n x n).
%   P: Positive semidefinite Hermitian matrix (n x n).
%
% Notes:
%   P is always unique; Q is unique when A is nonsingular.
%
% References:
%   N. J. Higham, "Computing the polar decomposition - with applications,"
%   SIAM Journal on Scientific and Statistical Computing, vol. 7, no. 4,
%   pp. 1160-1174, 1986, doi:10.1137/0907079.
%
% Revision History:
%   2019: First release.
%   2023: Renamed from deprecated version PolarDecomposition.
%
% Authors:
%   Reza Sameni, 2019-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[m, n] = size(A);
if m ~= n
    error('Input matrix should be square');
end

if nargin > 1 && ~isempty(varargin{1})
    side = varargin{1};
    if ~isequal(side, 'right') && ~isequal(side, 'left')
        error('Unknown mode');
    end
else
    side = 'right';
end

% Both factors from the SVD A = U*S*V': the unitary factor drops the singular values
[U, S, V] = svd(A);
Q = U * V';

% The Hermitian factor carries the singular values, in the right (V) or left (U) basis
switch side
    case 'right'
        P = V * S * V';
    case 'left'
        P = U * S * U';
end
