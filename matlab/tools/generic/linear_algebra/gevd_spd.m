function [W, lambda, regularized] = gevd_spd(M1, M2, fix_signs, rel_floor)
% gevd_spd - Generalized eigenvalue decomposition of a symmetric-definite matrix pair, in descending order.
%
%   Solves M1*w = lambda*M2*w for a symmetric M1 and a symmetric positive
%   definite M2 and returns the generalized eigenvectors as the rows of a
%   separating matrix W, sorted by descending eigenvalue. The eigenvectors
%   are the stationary points of the Rayleigh quotient w'*M1*w / w'*M2*w
%   (the first row maximizes it), i.e. of the ratio of a "desired"
%   second-order statistic (lagged, band-limited, periodic or nonstationary
%   covariance) to the total covariance; y = W*x then gives components
%   ranked by that ratio. This
%   is the shared GEVD step of the OSET source separation methods (pica,
%   amuse, nsca, sca_bp, sca_dft, sca_ma, sca_nsca, deflation_pica_den_kf,
%   deflation_pica_den_wden, notch_filter_sca), with a common
%   regularization of ill-conditioned covariance matrices so that MATLAB
%   and Python give the same components.
%
% Syntax:
%   [W, lambda, regularized] = gevd_spd(M1, M2)
%   [W, lambda, regularized] = gevd_spd(M1, M2, fix_signs)
%   [W, lambda, regularized] = gevd_spd(M1, M2, fix_signs, rel_floor)
%
% Inputs:
%   M1: First (numerator) matrix (N x N), e.g. a lagged or band-limited
%       covariance matrix.
%   M2: Second (denominator) matrix (N x N), e.g. a covariance matrix. It
%       should be positive definite; a positive semidefinite (rank
%       deficient) or indefinite M2 is regularized (see Notes).
%   fix_signs (optional): true for deterministic signs: the entry of largest
%       magnitude of each row of W is made positive (generalized
%       eigenvectors are defined up to a sign). Default: false (the signs
%       returned by eig).
%   rel_floor (optional): Relative eigenvalue floor of M2, a scalar in
%       (0, 1): the eigenvalues of M2 below rel_floor*lmax (lmax: the largest
%       eigenvalue of M2) are raised to it (see Notes). Default ([]):
%       sqrt(eps) (about 1.5e-8, eps = eps(1)).
%
% Outputs:
%   W: Separating matrix (N x N): the generalized eigenvectors as rows,
%       sorted by descending generalized eigenvalue and normalized to
%       W*M2*W' = I (M2 after the symmetrization and the regularization).
%   lambda: Generalized eigenvalues in descending order (N x 1).
%   regularized: true if M2 was regularized (step 2 below).
%
% Notes:
%   The steps are:
%   1. Both matrices are symmetrized: M <- (M + M')/2 (estimated lagged
%      covariances are not exactly symmetric).
%   2. If the smallest eigenvalue of M2 is <= floor = rel_floor*lmax, where
%      lmax is the largest eigenvalue of M2, the eigenvalues of M2 that are
%      <= floor are raised to floor and M2 is rebuilt from its eigenvectors
%      U (M2 <- U*diag(l)*U', then symmetrized). Otherwise M2 is not
%      touched, so the result is identical to eig(M1, M2, 'chol') whenever
%      M2 is positive definite above the floor.
%      The default relative floor sqrt(eps) (about 1.5e-8) keeps the
%      rounding errors of the rebuilt matrix (about eps*lmax, times the
%      matrix size) far below the floor, so the regularized directions have
%      a well-defined denominator, the condition number of M2 is at most
%      1/sqrt(eps) (about 6.7e7) and the results are reproducible across
%      platforms and languages (with a floor of the order of eps*lmax the
%      rebuilt matrix is dominated by rounding and the components become
%      platform dependent). The floor makes indefinite matrices (e.g. lagged
%      covariances) usable: the regularized directions get generalized
%      eigenvalues of the order of w'*M1*w/floor, i.e. they rank first (or
%      last, if w'*M1*w < 0).
%      With linearly dependent channels (a rank-deficient M1 and M2), the
%      components in their common null space are undefined (0/0): their
%      eigenvalues and separating vectors are arbitrary and may differ
%      between platforms; this is not a supported use case.
%   3. Cholesky-based GEVD: eig(M1, M2, 'chol'). An error
%      (gevd_spd:notPositiveDefinite) is raised if the Cholesky
%      factorization of M2 fails (instead of the silent QZ fallback of
%      eig).
%   4. Eigenvalues sorted in descending order (sort(..., 'descend'), stable
%      for ties).
%   5. Optionally, deterministic signs (fix_signs).
%   The Python counterpart is the private helper
%   oset.generic.linear_algebra._gevd.gevd_spd (same steps and results).
%
% Example:
%   % AMUSE-type separation: lag-1 covariance against the zero-lag covariance
%   x = randn(3, 1000);
%   [W, lambda] = gevd_spd(x(:, 2 : end) * x(:, 1 : end - 1)', x * x', true);
%   y = W * x; % components ranked by their lag-1 autocorrelation
%
% References:
%   L. Parra and P. Sajda, "Blind source separation via generalized
%   eigenvalue decomposition," Journal of Machine Learning Research, vol. 4,
%   pp. 1261-1269, 2003.
%   G. H. Golub and C. F. Van Loan, Matrix Computations, 3rd ed. Baltimore,
%   MD: Johns Hopkins University Press, 1996, Section 8.7 (the
%   symmetric-definite generalized eigenproblem).
%
% Revision History:
%   2026: First release (shared GEVD step of the OSET source separation
%       functions).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(fix_signs)
    fix_signs = false;
end
if nargin < 4 || isempty(rel_floor)
    rel_floor = sqrt(eps);
elseif ~(isscalar(rel_floor) && isreal(rel_floor) && rel_floor > 0 && rel_floor < 1)
    error('gevd_spd:rel_floor', 'rel_floor must be a scalar in (0, 1).');
end

% 1. Symmetrization (no change for exactly symmetric matrices)
M1 = (M1 + M1') / 2;
M2 = (M2 + M2') / 2;

% 2. Regularization of the second matrix, only when its smallest eigenvalue
% is not above the floor rel_floor*lmax
[U, L] = eig(M2);
l = diag(L);
lmax = max(l);
if ~(lmax > 0)
    error('gevd_spd:denominator', 'the second matrix has no positive eigenvalue');
end
threshold = rel_floor * lmax;
regularized = min(l) <= threshold;
if regularized
    l(l <= threshold) = threshold;
    M2 = U * diag(l) * U';
    M2 = (M2 + M2') / 2;
end

% 3. Cholesky-based generalized eigenvalue decomposition; checked first so that
% eig does not fall back silently to the QZ algorithm
[~, p] = chol(M2);
if p > 0
    error('gevd_spd:notPositiveDefinite', 'the Cholesky factorization of the second matrix failed');
end
[V, D] = eig(M1, M2, 'chol');

% 4. Descending order
[lambda, I] = sort(diag(D), 'descend');
W = V(:, I)';

% 5. Deterministic signs: the entry of largest magnitude of each row of W is
% positive
if fix_signs
    [~, imax] = max(abs(W), [], 2);
    W = W .* sign(W(sub2ind(size(W), (1:size(W, 1))', imax)));
end
end
