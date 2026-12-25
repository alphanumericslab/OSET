% example_householder_triangularization_02 - Householder's 1958 reflections
%   nulling the off-diagonal entries of a matrix column or row (a naive
%   implementation).
%
%   Ref: Householder, Alston S. "Unitary triangularization of a nonsymmetric
%   matrix." Journal of the ACM (JACM) 5.4 (1958): 339-342.
%
% Revision History:
%   2019: First release (testHouseholderTriangularization02)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/generic/example_householder_triangularization_02.py
%   2026: Renamed from test_householder_triangularization_02 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Householder reflections nulling the off-diagonal entries of a matrix column or row
% Householder reflections (see `example_householder_triangularization_01`) can null all the entries of a
% column but one (when applied from the left, $H^T A$) or all the entries of a row but one (when
% applied from the right, $A H$). This example does both for a 4 x 4 matrix.
%
% What to look for: column 2 of $B$ and row 3 of $C$ have a single nonzero entry; both reflections
% have a determinant of $-1$.

clear
close all
clc

%% Nulling a column and a row
% an arbitrary square matrix
A = [6 5 -1 4; 5 22 3 2; -1 3 37 5 ; 4 2 5 10]
N = 4;

col = 2;
row = 3;

I = eye(N);

% Null a column
v = I(:, col);
a = A(:, col);
alpha = sqrt(a'*a); % the first square root
mu = sqrt(2*alpha*(alpha - v'*a)); % the second square root
u = (a - alpha*v)/mu; % the reciprocation
H = (I - 2*(u*u'));
det_col = det(H)
B = H'*A

% Null a row
v = I(row, :)';
a = A(row, :)';
alpha = sqrt(a'*a); % the first square root
mu = sqrt(2*alpha*(alpha - v'*a)); % the second square root
u = (a - alpha*v)/mu; % the reciprocation
H = (I - 2*(u*u'));
det_row = det(H)
C = A*H
