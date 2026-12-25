function [V, d, delta, similarity, epsilon] = laplacian_eigenmap(C, kappa)
% laplacian_eigenmap - Laplacian eigenmap embedding of a set of positive definite matrices.
%
%   Embeds K symmetric positive definite matrices C_1, ..., C_K (e.g. the
%   spatial covariance matrices of K multichannel ECG or EEG segments) in a
%   low-dimensional space where similar matrices are close, as follows:
%   1. Distance: the squared affine-invariant Riemannian distance between
%      C_i and C_j, delta(i, j) = sum_n log(lambda_n)^2, with lambda_n the
%      generalized eigenvalues of the pair (C_i, C_j); it is invariant to any
%      invertible linear transformation of the channels.
%   2. Similarity: a Gaussian kernel exp(-delta/epsilon), with the scale
%      epsilon = kappa times the median of the pairwise distances.
%   3. Embedding: eigendecomposition of the normalized similarity matrix
%      D^(-1/2)*similarity*D^(-1/2), with D the diagonal matrix of the row
%      sums (degrees). Its eigenvectors, in descending order of eigenvalue,
%      are those of the normalized graph Laplacian I - D^(-1/2)*similarity*D^(-1/2)
%      in ascending order; the first one (eigenvalue 1) is trivial (it is
%      proportional to sqrt of the degrees) and the next ones give the
%      embedding coordinates of the K matrices (Belkin and Niyogi use
%      D^(-1/2)*V, the generalized eigenvectors of the Laplacian).
%
% Syntax:
%   [V, d, delta, similarity, epsilon] = laplacian_eigenmap(C, kappa)
%
% Inputs:
%   C: N x N x K array of K symmetric positive definite matrices.
%   kappa: Positive scale factor of the kernel width, relative to the median
%       pairwise distance (e.g. 1).
%
% Outputs:
%   V: K x K matrix of eigenvectors (columns) of the normalized similarity
%       matrix, in descending order of eigenvalue.
%   d: Corresponding eigenvalues in descending order (K x 1, in (-1, 1]).
%   delta: K x K matrix of squared Riemannian distances.
%   similarity: K x K similarity (kernel) matrix exp(-delta/epsilon).
%   epsilon: Kernel scale, kappa times the median of the pairwise distances.
%
% Notes:
%   - A singular (positive semidefinite) matrix has zero or infinite
%     generalized eigenvalues with the others; its distances are then Inf.
%   - Eigenvectors are defined up to a sign.
%
% References:
%   M. Belkin and P. Niyogi, "Laplacian eigenmaps for dimensionality
%   reduction and data representation," Neural Computation, vol. 15, no. 6,
%   pp. 1373-1396, 2003, doi:10.1162/089976603321780317.
%   X. Pennec, P. Fillard and N. Ayache, "A Riemannian framework for tensor
%   computing," International Journal of Computer Vision, vol. 66, no. 1,
%   pp. 41-66, 2006, doi:10.1007/s11263-005-3222-z.
%
% Revision History:
%   2020: First release.
%   2023: Renamed from deprecated version LaplacianEigenmap().
%
% Authors:
%   Reza Sameni, 2020-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

K = size(C, 3);   % Number of matrices in the tensor
delta = zeros(K);   % Initialize the eigen-map distance matrix

% Pairwise squared affine-invariant Riemannian distances
for i = 1 : K-1
    for j = i + 1 : K
        lambdas = eig(C(:, :, i), C(:, :, j)); % generalized eigenvalues of the pair
        delta(i, j) = sum(log(abs(lambdas)).^2);
        delta(j, i) = delta(i, j);
    end
end

% Gaussian kernel with a width relative to the median distance between distinct pairs
mask = logical(triu(ones(K), 1));
dd = delta(mask);
epsilon = kappa * median(dd(:));
similarity = exp(-delta / epsilon);

% Degree-normalized similarity D^(-1/2)*similarity*D^(-1/2); its leading eigenvectors are
% the smoothest eigenvectors of the normalized graph Laplacian
S = diag(1 ./ sqrt(sum(similarity, 2)));
[V, D] = eig(S * similarity * S);
[d, I] = sort(diag(D), 'descend');
V = V(:, I);

