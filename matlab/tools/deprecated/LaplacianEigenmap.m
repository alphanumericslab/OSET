function [V, d, delta, similarity, epsilon] = LaplacianEigenmap(C, kappa)
% LaplacianEigenmap - Deprecated: use laplacian_eigenmap instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('LaplacianEigenmap has been deprecated. Use laplacian_eigenmap instead.');
[V, d, delta, similarity, epsilon] = laplacian_eigenmap(C, kappa);
