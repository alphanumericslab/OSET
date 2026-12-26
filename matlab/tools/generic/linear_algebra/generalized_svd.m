function [U, S, V] = generalized_svd(A, X, Y)
% generalized_svd - Generalized singular value decomposition with row and column metrics.
%
%   Decomposes A as A = U*S*V', where the columns of U are orthonormal in the
%   metric X (U'*X*U = I) and those of V in the metric Y (V'*Y*V = I), with S
%   diagonal and non-negative. This is the generalized SVD of Abdi (2007),
%   used e.g. in correspondence analysis and weighted PCA, where X and Y
%   weight the rows (observations) and the columns (variables) of A. It is
%   not MATLAB's gsvd (the joint decomposition of two matrices).
%
%   Computation: with the symmetric square roots X^(1/2) and Y^(1/2), the ordinary
%   SVD X^(1/2)*A*Y^(1/2) = Q*S*R' gives U = X^(-1/2)*Q and V = Y^(-1/2)*R.
%   Then U*S*V' = A and U'*X*U = Q'*Q = I (likewise for V).
%
% Syntax:
%   [U, S, V] = generalized_svd(A, X, Y)
%
% Inputs:
%   A: Rectangular matrix (m x n).
%   X: Symmetric positive definite matrix (m x m), row metric of A.
%   Y: Symmetric positive definite matrix (n x n), column metric of A.
%
% Outputs:
%   U: m x m matrix of left generalized singular vectors, U'*X*U = I_m.
%   S: m x n diagonal matrix of generalized singular values, in descending
%       order.
%   V: n x n matrix of right generalized singular vectors, V'*Y*V = I_n.
%
% Notes:
%   Singular vectors are defined up to a common sign per pair of columns of U
%   and V.
%
% References:
%   H. Abdi, "Singular value decomposition (SVD) and generalized singular
%   value decomposition (GSVD)," in N. J. Salkind (Ed.), Encyclopedia of
%   Measurement and Statistics, Thousand Oaks, CA: Sage, pp. 907-912, 2007.
%
% Revision History:
%   2019: First release.
%   2023: Renamed from deprecated version GeneralizedSVD().
%   2026 (v5.1.0): Python fixed to read a 1-D A as one column vector;
%       results unchanged here.
%
% Authors:
%   Reza Sameni, 2019-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Map to the Euclidean metric with the symmetric square roots of the metrics
x = sqrtm(X);
y = sqrtm(Y);

B = x * A * y;
[Q, S, R] = svd(B);

% Back to the original metrics: U'*X*U = Q'*Q = I and V'*Y*V = R'*R = I
U = x\Q;
V = y\R;
