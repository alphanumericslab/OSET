% example_orthogonal_procrustes - The nearest orthogonal matrix (orthogonal
%   Procrustes problem) by SVD, by the matrix square root and by
%   recursions. Refer to: https://en.wikipedia.org/wiki/Orthogonal_matrix
%
% Revision History:
%   2019: First release (testOrthogonalProcrustesProblem)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/generic/example_orthogonal_procrustes.py
%   2026: The recursion described as coded; its convergence against the
%       Newton iteration (Higham 1986): the legacy recursion is unstable
%       when sigma_max/sigma_min > 3; Schonemann 1966.
%   2026: Renamed from test_orthogonal_procrustes (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The nearest orthogonal matrix (orthogonal Procrustes problem): SVD, matrix square root, recursions
% The orthogonal Procrustes problem asks for the orthogonal matrix $R$ nearest to a given matrix $M$
% (in the Frobenius norm). Its solution is the orthogonal factor of the polar decomposition
% $M = R H$ ($H$ symmetric positive definite): P. H. Schönemann, "A generalized solution of the
% orthogonal Procrustes problem," Psychometrika 31(1):1-10, 1966,
% doi:10.1007/BF02289451. It can be computed in several ways:
%
% * from the SVD $M = U S V^T$: $R_1 = U V^T$;
% * by the matrix square root: $R_2 = M (M^T M)^{-1/2}$;
% * by the recursion of this legacy example, $Q_{k+1} = 2 M (Q_k^{-1} M + M^T Q_k)^{-1}$ from $Q_0 = M$
%   (pseudo-inverses), whose fixed point is $R$ ($R^{-1} M = M^T R = H$): $R_3$ after 10 iterations;
% * by the Newton iteration $Z_{k+1} = (Z_k + Z_k^{-T})/2$ from $Z_0 = M$: N. J. Higham, "Computing
%   the polar decomposition, with applications," SIAM J. Sci. Stat. Comput. 7(4):1160-1174, 1986,
%   doi:10.1137/0907079.
%
% What to look for: the SVD and the square root agree to machine precision, the legacy recursion
% does not: its error falls quadratically to about $10^{-10}$ and then grows again. Its fixed point is
% unstable: in the basis of the singular vectors of $M$, a small error $E$ ($Q = R(I + E)$, $E$ skew)
% becomes $E_{ij}(1 - \sigma_i/\sigma_j)/2$ at each step, so the rounding errors grow by up to
% $(\sigma_{max}/\sigma_{min} - 1)/2$ per iteration, which exceeds 1 when $\sigma_{max}/\sigma_{min} > 3$.
% The Newton iteration converges as fast and stays at machine precision. Try other N (the spread of
% the singular values of a Gaussian matrix grows with N).

clear
close all
clc

%% Solutions of the orthogonal Procrustes problem
% A 5 x 5 Gaussian matrix M; the SVD and square root solutions, and 10 iterations of the legacy
% recursion.
N = 5
M = randn(N)

[U, S, V] = svd(M);
sv = diag(S);
R1 = U*V'                                    % the SVD approach

R2 = M*(M'*M)^(-0.5)                         % the square root method

n_iter = 10;
Q = M;
for k = 1 : n_iter                           % the legacy recursive method
    Q = 2*M*pinv(pinv(Q)* M + M'*Q);
end
R3 = Q
fprintf('singular values of M: %s; sigma_max/sigma_min = %.1f, error growth factor (sigma_max/sigma_min - 1)/2 = %.1f\n', ...
    mat2str(sv', 3), sv(1)/sv(end), (sv(1)/sv(end) - 1)/2);
fprintf('|R1 - R2| = %.1e, |R1 - R3| = %.1e, |R1''R1 - I| = %.1e\n', max(abs(R1(:) - R2(:))), ...
    max(abs(R1(:) - R3(:))), max(max(abs(R1'*R1 - eye(N)))));

%% Convergence of the two recursions
% The Frobenius distance to the SVD solution over 20 iterations of the legacy recursion and of the
% Newton iteration, on a logarithmic scale; the dotted line is the machine precision (eps) times
% $\sqrt{N}$.
%
% What to look for: both converge quadratically over the first iterations (the number of correct
% digits doubles); the legacy recursion then diverges, its error growing by about the factor
% $(\sigma_{max}/\sigma_{min} - 1)/2$ per iteration (its value after 10 iterations, $R_3$, is far from
% machine precision), while the Newton iteration stays at machine precision.
n_show = 20;
err_legacy = zeros(1, n_show);
err_newton = zeros(1, n_show);
Q = M;
Z = M;
for k = 1 : n_show
    Q = 2*M*pinv(pinv(Q)*M + M'*Q);
    Z = (Z + inv(Z)')/2;
    err_legacy(k) = norm(Q - R1, 'fro');
    err_newton(k) = norm(Z - R1, 'fro');
end
fprintf('Newton iteration after %d iterations: |R1 - Z| = %.1e\n', n_show, max(abs(R1(:) - Z(:))));
figure('Units', 'inches', 'Position', [1 1 10.5 5.5]);
it = 1 : n_show;
semilogy(it, err_legacy, 'o-', 'Color', [0.839 0.153 0.157], 'MarkerFaceColor', [0.839 0.153 0.157]);
hold on;
semilogy(it, err_newton, 's-', 'Color', [0.122 0.467 0.706], 'MarkerFaceColor', [0.122 0.467 0.706]);
yline(eps*sqrt(N), 'k:');
xline(n_iter, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
text(n_iter + 0.2, 1e-2, 'R_3 (10 iterations)', 'Color', [0.3 0.3 0.3], 'FontSize', 9);
xticks(it(2:2:end));
xlabel('iteration k'); ylabel('||Q_k - R_1||_F');
title('The legacy recursion is unstable; the Newton iteration is not');
legend('legacy: Q \leftarrow 2M(Q^{-1}M + M^TQ)^{-1}', 'Newton: Z \leftarrow (Z + Z^{-T})/2', 'eps sqrt(N)', ...
    'Location', 'northeastoutside', 'FontSize', 9);
grid on;
