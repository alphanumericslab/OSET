% example_householder_triangularization_03 - Matrix triangularization by
%   successive Householder reflections (upper triangular column-wise, lower
%   triangular row-wise; a naive implementation).
%
%   Ref: Householder, Alston S. "Unitary triangularization of a nonsymmetric
%   matrix." Journal of the ACM (JACM) 5.4 (1958): 339-342.
%
% Revision History:
%   2019: First release (testHouseholderTriangularization03)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/generic/example_householder_triangularization_03.py
%   2026: Renamed from test_householder_triangularization_03 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Matrix triangularization by successive Householder reflections (upper by columns, lower by rows)
% Applying Householder reflections successively to the columns of a matrix makes it upper
% triangular (the QR decomposition: $A = Q R$ with $Q$ the product of the reflections); applying them
% to the rows makes it lower triangular. This example triangularizes a 4 x 4 matrix both ways.
%
% What to look for: $B$ is upper triangular and $C$ is lower triangular (up to round-off errors).

clear
close all
clc

%% Upper and lower triangularization
% an arbitrary square matrix
A = [6 5 -1 4; 5 22 3 2; -1 3 37 5 ; 4 2 5 10]
N = 4;

I = eye(N);

% column-wise (upper-triangular)
B = A;
for col = 1:N
    v = I(:, col);
    a = B(:, col);
    a(1:col-1) = 0; % to leave the previous rows untouched
    alpha = sqrt(a'*a); % the first square root
    mu = sqrt(2*alpha*(alpha - v'*a)); % the second square root
    u = (a - alpha*v)/mu; % the reciprocation
    H = (I - 2*(u*u'));
    B = H'*B
end

% row-wise (lower-triangular)
C = A
for row = 1:N
    v = I(row, :)';
    a = C(row, :)';
    a(1:row-1) = 0; % to leave the previous columns untouched
    alpha = sqrt(a'*a); % the first square root
    mu = sqrt(2*alpha*(alpha - v'*a)); % the second square root
    u = (a - alpha*v)/mu; % the reciprocation
    H = (I - 2*(u*u'));
    C = C*H
end
