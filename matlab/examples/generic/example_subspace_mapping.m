% Test function for subspace_mapping
%
% Reza Sameni, 2025
%
% Revision History:
%   2026: Renamed from test_subspace_mapping (the test_ prefix is reserved for the unit tests).

%% Subspace mapping (scaling + rotation) between random subspaces: single-shot vs iterative
% `subspace_mapping` finds the scaling and rotation that best map one set of vectors (a subspace) onto
% another. This Monte Carlo experiment compares the single-shot solution with the iterative one on
% 1000 pairs of random subspaces (32-dimensional data, 3-dimensional subspaces) and reports the mapping
% errors.
%
% What to look for: the error distributions of the two methods and their means; the iterative method
% gives equal or smaller errors in every trial (the printed minimum of e1 - e2 is not negative), at a
% higher computational cost. The errors stay large because independent random subspaces cannot be
% mapped closely onto each other by a scaling and a rotation.

close all
clear
clc

%% Monte Carlo comparison
% Parameters
ITR = 10;
K = 1000;
dim1 = 32;
dim2 = 3;

% Preallocate
e1 = zeros(1, K);
e2 = zeros(1, K);

tic
% Monte Carlo comparison
for k = 1:K
    A = randn(dim1, dim2);
    B = randn(dim1, dim2);
    [~, ~, e1(k)] = subspace_mapping(A, B, 1, 'rotate');
    [~, ~, e2(k)] = subspace_mapping(A, B, ITR, 'rotate');
end
toc

%% Results
% Plot results
figure
subplot(2,1,1)
plot(e1, 'bx', 'MarkerSize', 10, 'LineWidth', 1.2)
hold on
plot(e2, 'ro', 'MarkerSize', 10, 'LineWidth', 1.2)
grid on
legend({'Single-shot', sprintf('%d-iteration', ITR)}, 'Location', 'best')
xlabel('Monte Carlo trial')
ylabel('Frobenius Error')
title('Subspace Mapping Convergence')
set(gca, 'FontSize', 13)

subplot(2,1,2)
plot(e1 - e2, 'ko', 'MarkerSize', 8, 'LineWidth', 1.2)
grid on
xlabel('Monte Carlo trial')
ylabel('\Delta Error (Single - Iterative)')
set(gca, 'FontSize', 13)

e1_mean = mean(e1)

e2_mean = mean(e2)

min_e1_minus_e2 = min(e1 - e2)
