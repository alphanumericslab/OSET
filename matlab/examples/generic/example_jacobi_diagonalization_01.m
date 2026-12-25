% example_jacobi_diagonalization_01 - Jacobi's algorithm for symmetric matrix
%   diagonalization: the cyclic-by-row algorithm.
%
%   Ref: Golub, Gene H., and Charles F. Van Loan. Matrix computations. JHU
%   Press, 1996, Sec 8.4
%
% Revision History:
%   2019: First release (testJacobiDiagonalization01, a function)
%   2026: Renamed (snake_case); a script with a local function, so that its
%       results stay in the workspace. Python twin:
%       python/examples/generic/example_jacobi_diagonalization_01.py
%   2026: The off-diagonal norm after each rotation on a logarithmic scale,
%       with the sweeps marked and the classical algorithm for comparison;
%       the matrix after each sweep.
%   2026: Renamed from test_jacobi_diagonalization_01 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Jacobi's cyclic-by-row algorithm for symmetric matrix diagonalization (error per sweep and pair)
% The Jacobi method diagonalizes a symmetric matrix by a sequence of plane (Givens) rotations, each
% of which zeroes one off-diagonal pair $(p, q)$; the rotation angle comes from the symmetric 2 x 2
% Schur decomposition (`sym_schur2`). The cyclic-by-row version visits all the pairs in a fixed order
% in each sweep (Golub and Van Loan, Matrix Computations, Sec. 8.4). The product of the rotations
% gives the eigenvectors, and the diagonal of the result the eigenvalues. Jacobi rotations are also
% the building block of joint diagonalization algorithms such as JADE.
%
% What to look for: the off-diagonal norm $\|\mathrm{off}(P)\|_F$ (the Frobenius norm of the
% off-diagonal part) after each rotation, on a logarithmic scale, with the ends of the sweeps marked:
% it falls slowly in the first sweep and then quadratically (the number of correct digits roughly
% doubles per sweep) down to the rounding floor; the classical algorithm (largest entry first,
% example_jacobi_diagonalization_02) on the same matrix gets there in fewer rotations (18 against 22),
% at the cost of a search for the largest entry before each rotation. The matrix
% images show the off-diagonal entries vanish sweep after sweep; after four sweeps, the diagonal of
% $P$ matches the eigenvalues of $A$.

clear
close all
clc
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055];

A = [6 5 -1 4; 5 22 3 2; -1 3 37 5 ; 4 2 5 10];

%% Cyclic-by-row sweeps
% A 4 x 4 symmetric matrix A, four sweeps of 6 rotations (the pairs (1,2), (1,3), ..., (3,4)). The
% off-diagonal energy (the sum of the squared off-diagonal entries) is recorded after each rotation (e)
% and the matrix after each sweep.
N = 4;
ITR = 4;
P = A;
e = zeros(1, ITR*N*(N - 1)/2);       % off-diagonal energy after each rotation
r = 0;
U = eye(N);
P_sweeps = {A};
for k = 1 : ITR
    for i = 1 : N - 1
        for j = i + 1 : N
            [c, s] = sym_schur2(P(i, i), P(j, j), P(i, j));
            Uk = eye(N);
            Uk(i, i) = c;
            Uk(i, j) = s;
            Uk(j, i) = -s;
            Uk(j, j) = c;

            P = Uk' * P * Uk;
            r = r + 1;
            e(r) = sum(sum((P - diag(diag(P))).^2));
            U = U * Uk;
        end
    end
    P_sweeps{end + 1} = P; %#ok<SAGROW>
end
off_cyclic = sqrt(e);                 % off-diagonal Frobenius norm after each rotation
P
U
eig(A)'
fprintf('sorted diagonal of P - eig(A): %s\n', mat2str(sort(diag(P))' - eig(A)', 3));

%% The classical algorithm on the same matrix, for comparison
P_c = A;
off_classical = zeros(size(off_cyclic));
for k = 1 : length(off_cyclic)
    B = triu(abs(P_c), 1);
    [i, j] = find(B == max(B(:)), 1);
    [c, s] = sym_schur2(P_c(i, i), P_c(j, j), P_c(i, j));
    Uk = eye(N);
    Uk(i, i) = c; Uk(i, j) = s; Uk(j, i) = -s; Uk(j, j) = c;
    P_c = Uk' * P_c * Uk;
    off_classical(k) = norm(P_c - diag(diag(P_c)), 'fro');
end

%% Convergence
% What to look for: the cyclic sweeps (dots; the dashed lines mark the end of each sweep) and the
% classical algorithm (squares) both reach the rounding floor, of the order of machine precision times
% $\|A\|_F$ (dotted): the classical algorithm after 18 rotations, the cyclic one after 22, early in its
% fourth sweep. Within a sweep the norm hardly changes when a rotation zeroes an entry that was already
% small; the last entry rotated in a sweep (pair (3,4)) is then the smallest one (next figure).
rot = 1 : length(off_cyclic);
n_pairs = N*(N - 1)/2;
figure('Units', 'inches', 'Position', [1 1 10.5 5.5]);
semilogy(rot, off_cyclic, 'o-', 'Color', line_colors(1, :), 'MarkerFaceColor', line_colors(1, :));
hold on;
semilogy(rot, off_classical, 's-', 'Color', line_colors(2, :), 'MarkerFaceColor', line_colors(2, :), 'MarkerSize', 5);
for k = 1 : ITR
    xline(k*n_pairs + 0.5, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    text(k*n_pairs - n_pairs/2 + 0.5, 3e2, sprintf('sweep %d', k), 'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', [0.3 0.3 0.3]);
end
yline(eps*norm(A, 'fro'), 'k:');
ylim([1e-17 1e3]);
xlabel('rotation'); ylabel('||off(P)||_F');
title('Quadratic convergence of the Jacobi sweeps, down to the rounding floor');
legend('cyclic-by-row', 'classical (largest entry first)', 'eps ||A||_F', 'Location', 'northeastoutside', 'FontSize', 9);
grid on;

%% The matrix after each sweep
% $\log_{10}|P_{ij}|$ for A and after each cyclic sweep (shared colour scale; entries below
% $10^{-16}$ are clipped).
%
% What to look for: the diagonal keeps the energy (it converges to the eigenvalues of A, in no
% particular order) while the off-diagonal entries fall by orders of magnitude at each sweep.
figure('Units', 'inches', 'Position', [1 1 14 3.4]);
tl = tiledlayout(1, ITR + 1, 'TileSpacing', 'compact');
for k = 1 : ITR + 1
    nexttile;
    imagesc(log10(max(abs(P_sweeps{k}), 1e-16)), [-16 2]);
    axis image; colormap(gca, parula);
    if k == 1, title('A'); else, title(sprintf('after sweep %d', k - 1)); end
    xticks(1:N); yticks(1:N);
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'log_{10}|P_{ij}|';
title(tl, 'The off-diagonal entries vanish sweep after sweep');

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
