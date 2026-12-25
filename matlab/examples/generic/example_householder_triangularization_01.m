% example_householder_triangularization_01 - Householder's 1958 reflection
%   nulling all but one entry of a matrix column (a naive implementation).
%
%   Ref: Householder, Alston S. "Unitary triangularization of a nonsymmetric
%   matrix." Journal of the ACM (JACM) 5.4 (1958): 339-342.
%
% Revision History:
%   2019: First release (testHouseholderTriangularization01)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/generic/example_householder_triangularization_01.py
%   2026: Renamed from test_householder_triangularization_01 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Householder's 1958 reflection nulling all but one entry of a matrix column
% A Householder reflection $H = I - 2 u u^T$ (with $\|u\| = 1$) reflects vectors about the hyperplane
% orthogonal to $u$. With a suitable $u$, it maps a given vector $a$ onto a multiple of a unit vector
% $v$, so that all but one entry of $a$ become zero. Householder (1958) used successive reflections to
% triangularize matrices; this is the basis of the QR decomposition.
%
% This example builds the reflection that maps column 2 of a 4 x 4 matrix onto the second unit
% vector, and applies it to the matrix.
%
% What to look for: $\det H = -1$ (a reflection), and column 2 of $B = H^T A$ has a single nonzero
% entry.

clear
close all
clc

%% The reflection of one column
% an arbitrary square matrix
A = [6 5 -1 4; 5 22 3 2; -1 3 37 5 ; 4 2 5 10];
N = 4;

col = 2;

I = eye(N);
v = I(:, col);
a = A(:, col);
alpha = sqrt(a'*a); % the first square root
mu = sqrt(2*alpha*(alpha - v'*a)); % the second square root
u = (a - alpha*v)/mu; % the reciprocation
H = (I - 2*(u*u'));
d = det(H);
B = H'*A;

d
A
B
