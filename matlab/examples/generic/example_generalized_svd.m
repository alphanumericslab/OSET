% example_generalized_svd - Generalized singular value decomposition with row
%   and column metrics: A = U*S*V' with U'*X*U = I and V'*Y*V = I.
%
% Revision History:
%   2019: First release (testGeneralizedSVD)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/generic/example_generalized_svd.py
%   2026: Renamed from test_generalized_svd (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Generalized SVD with row and column metrics: A = U S V' with U'XU = I and V'YV = I
% The generalized singular value decomposition (GSVD) of a matrix $A$ with a row metric $X$ and a
% column metric $Y$ (positive definite matrices) is $A = U S V^T$ with $U^T X U = I$ and
% $V^T Y V = I$, instead of the orthonormality of the ordinary SVD. It is used, for example, in
% correspondence analysis and in constrained subspace methods. This example computes the GSVD of a
% random 3 x 5 matrix and checks the reconstruction and the two constraints.
%
% What to look for: the reconstruction error is at machine precision, and the constraint matrices are
% identity matrices.

clear
close all
clc

%% Random matrix and metrics
m = 3; % row dimensions
n = 5; % column dimensions

% the matrix used in SVD; replace with the desired matrix
A = randn(m, n)

% the PD matrix used as the row-wise constraints on A
x = randn(m);
X = x*x'
X_eigs = eig(X)

% the PD matrix used as the column-wise constraints on A
y = randn(n);
Y = y*y'
Y_eigs = eig(Y)

%% GSVD and checks
[U, S, V] = generalized_svd(A, X, Y)

reconstruction_error = A - U*S*V'
row_constraint = U'*X*U
column_constraint = V'*Y*V
