% example_jacobi_diagonalization_02 - Jacobi's algorithm for symmetric matrix
%   diagonalization: the classical Jacobi algorithm (largest off-diagonal
%   entry first).
%
%   Ref: Golub, Gene H., and Charles F. Van Loan. Matrix computations. JHU
%   Press, 1996, Sec 8.4
%
% Revision History:
%   2019: First release (testJacobiDiagonalization02, a function)
%   2026: Renamed (snake_case); a script with a local function, so that its
%       results stay in the workspace. Python twin:
%       python/examples/generic/example_jacobi_diagonalization_02.py
%   2026: The off-diagonal norm, the largest off-diagonal entry and the
%       eigenvalue error after each rotation; the rounding floor explained.
%   2026: Renamed from test_jacobi_diagonalization_02 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The classical Jacobi algorithm for symmetric matrix diagonalization (largest entry first)
% The classical Jacobi algorithm for symmetric matrix diagonalization (largest entry first).
%
% The classical Jacobi algorithm (Golub and Van Loan, Sec. 8.4) zeroes, at each step, the largest
% off-diagonal entry of the symmetric matrix with a plane rotation. Each step reduces the
% off-diagonal norm; compared with the cyclic version, it requires a search for the largest entry
% but needs fewer rotations.
%
% What to look for: the off-diagonal norm $\|\mathrm{off}(P)\|_F$ and the largest off-diagonal entry,
% on a logarithmic scale, after each rotation: they fall until they reach the rounding floor (after
% about 18 rotations), where the remaining entries are rounding errors of the rotations, below
% machine precision times $\|A\|_F$; the off-diagonal energy $e$ (the squared norm, recorded by the legacy
% example) is then about $10^{-30}$, the -300 dB floor of the legacy plot. The sorted diagonal of $P$
% converges to the eigenvalues of $A$ as fast.

clear
close all
clc

A = [6 5 -1 4; 5 22 3 2; -1 3 37 5 ; 4 2 5 10];

%% Rotations of the largest off-diagonal entry
% 25 rotations; the off-diagonal energy e (sum of the squared off-diagonal entries) is recorded after
% each one, with the largest off-diagonal entry and the error of the sorted diagonal of P against the
% eigenvalues of A.
N = 4;
ITR = 25;
P = A;
e = zeros(1, ITR);
largest = zeros(1, ITR);              % the largest off-diagonal entry after each rotation
eig_err = zeros(1, ITR);              % max |sorted diag(P) - eig(A)|
lam = eig(A);
U = eye(N);
for k = 1 : ITR
    B = triu(abs(P), 1);
    [i, j] = find(B == max(B(:)), 1);
    [c, s] = sym_schur2(P(i, i), P(j, j), P(i, j));
    Uk = eye(N);
    Uk(i, i) = c;
    Uk(i, j) = s;
    Uk(j, i) = -s;
    Uk(j, j) = c;

    P = Uk' * P * Uk;
    e(k) = sum(sum((P - diag(diag(P))).^2));
    B = triu(abs(P), 1);
    largest(k) = max(B(:));
    eig_err(k) = max(abs(sort(diag(P)) - lam));
    U = U * Uk;
end
P
U
lam'
fprintf('off-diagonal energy at the end: %.1e (%.0f dB); eps*||A||_F = %.1e\n', e(end), 10*log10(e(end)), eps*norm(A, 'fro'));

%% Convergence
% What to look for: the off-diagonal norm (the square root of e), the largest off-diagonal entry and
% the eigenvalue error all fall to the rounding floor. There, the largest entry of the upper triangle
% (the one the algorithm searches and zeroes) keeps falling, while the norm stays near $10^{-15}$: in
% floating point, $U_k^T P U_k$ is not exactly symmetric, and the rounding errors left in the lower
% triangle (about $10^{-16}$ each) are never searched; that floor is the precision of the arithmetic.
rot = 1 : ITR;
figure('Units', 'inches', 'Position', [1 1 10.5 5.5]);
semilogy(rot, sqrt(e), 'o-', 'Color', [1.000 0.498 0.055], 'MarkerFaceColor', [1.000 0.498 0.055]);
hold on;
semilogy(rot, largest, '^-', 'Color', [0.173 0.627 0.173], 'MarkerFaceColor', [0.173 0.627 0.173], 'MarkerSize', 5);
semilogy(rot, eig_err, 's-', 'Color', [0.580 0.404 0.741], 'MarkerFaceColor', [0.580 0.404 0.741], 'MarkerSize', 5);
yline(eps*norm(A, 'fro'), 'k:');
xlabel('rotation'); ylabel('magnitude (same units as A)');
title('The classical Jacobi algorithm converges to the rounding floor in about 18 rotations');
legend('||off(P)||_F = sqrt(e)', 'largest off-diagonal entry', 'max |sorted diag(P) - eig(A)|', 'eps ||A||_F', ...
    'Location', 'northeastoutside', 'FontSize', 9);
grid on;

function [c, s] = sym_schur2(App, Aqq, Apq)
if(Apq ~= 0)
    tau = (Aqq - App)/(2*Apq);
    if(tau >= 0)
        t = 1/(tau + sqrt(1 + tau^2));
    else
        t = -1/(-tau + sqrt(1 + tau^2));
    end
    c = 1/sqrt(1 + t^2);
    s = t*c;
else
    c = 1;
    s = 0;
end
end
