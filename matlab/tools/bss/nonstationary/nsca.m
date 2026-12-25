function [y, W, A, B, C, lambda] = nsca(x, I, J, varargin)
% nsca - Nonstationary component analysis (NSCA): extraction of temporal nonstationarities from multichannel data.
%
%   Finds the linear combinations y = W*x of the channels whose energy is
%   largest in a time window I relative to a reference window J. The
%   separating vectors w (rows of W) maximize the Rayleigh quotient
%
%       lambda(w) = (w'*B*w) / (w'*C*w),
%
%   where B and C are the second-order statistics (covariance or
%   correlation, see mode) of x over the samples I and J. The maximizers are
%   the generalized eigenvectors of the matrix pair (B, C), B*w = lambda*C*w,
%   sorted by descending generalized eigenvalue. The first components are
%   therefore the most "active" during I relative to J (e.g. an ocular
%   artefact during the high-power segments of an EEG, an evoked response
%   after the stimuli, or a cardiac wave inside a window around the R-peaks),
%   and the last ones the least. The components are uncorrelated over both
%   windows: W*C*W' = I and W*B*W' = diag(lambda), so lambda(k) is the ratio
%   of the energy of the k-th component over I to its energy over J. NSCA is
%   used as the core of deflation-based subspace denoising (references 1 and
%   2): the first components are attenuated and the data are reconstructed
%   with A = pinv(W).
%
% Syntax:
%   [y, W, A, B, C, lambda] = nsca(x, I, J)
%   [y, W, A, B, C, lambda] = nsca(x, I, J, mode)
%   [y, W, A, B, C, lambda] = nsca(x, I, J, mode, legacy)
%
% Inputs:
%   x: multichannel signal, (N x T) matrix, N channels by T samples (any
%       amplitude unit, the same for all channels).
%   I: sample indices (vector of integers in 1:T) of the window of
%       interest, used for B.
%   J: sample indices (vector of integers in 1:T) of the reference window,
%       used for C; often 1:T.
%   mode (optional): second-order statistic of each window:
%       'COV'      - covariance matrix (the channel means are removed);
%       'CORR'     - correlation matrix x(:, I)*x(:, I)'/length(I) (the
%                    channel means are kept);
%       'SYMM-COV' - covariance of the samples mirrored about zero,
%                    [x(:, I), -x(:, I)]: the data are artificially
%                    zero-mean, so this equals the 'CORR' matrix up to the
%                    factor 2n/(2n - 1), n the number of samples (see
%                    reference 3).
%       Default ([]): 'COV'.
%   legacy (optional): logical scalar. true runs the implementation before
%       2026: eig(B, C, 'chol') without regularization of C (with the same
%       deterministic signs). Default ([] or false): gevd_spd (see Notes).
%
% Outputs:
%   y: components, (N x T) matrix, y = W*x, sorted by descending lambda
%       (dimensionless: unit power over window J, since W*C*W' = I).
%   W: separating matrix, (N x N); its rows are the generalized
%       eigenvectors, normalized so that W*C*W' = I (inverse units of x).
%   A: mixing matrix, (N x N), A = pinv(W) (units of x); A(:, k)*y(k, :) is the
%       contribution of the k-th component to x.
%   B: statistic of x over window I, (N x N), symmetrized (squared units of x).
%   C: statistic of x over window J, (N x N), symmetrized (squared units of x;
%       before the regularization of gevd_spd, if any).
%   lambda: generalized eigenvalues, (N x 1), in descending order
%       (dimensionless).
%
% Notes:
%   - The generalized eigenvalue decomposition of (B, C) is gevd_spd: when
%     the smallest eigenvalue of C is <= sqrt(eps)*lmax (lmax: its largest
%     eigenvalue), e.g. with fewer samples in J than channels, those
%     eigenvalues are raised to sqrt(eps)*lmax; otherwise the result is
%     identical to eig(B, C, 'chol') and to legacy = true. With legacy =
%     true and a C that is not positive definite, eig silently falls back
%     to the QZ algorithm.
%   - With linearly dependent channels, the components in the common null
%     space of B and C are undefined (0/0).
%   - The signs are deterministic: the entry of largest magnitude of each
%     row of W is positive.
%   - I and J are index vectors; logical masks are not supported ('CORR'
%     divides by length(I) and length(J)).
%   - An unknown mode raises an error; a legacy value that is not a logical
%     or numeric scalar raises 'nsca:legacy'.
%   - nonstationary_component_analysis is an alias of nsca (same arguments).
%
% Example:
%   % A transient source active only in samples 2001-2500, mixed into three
%   % channels with a sinusoidal background and noise
%   fs = 500; T = 5000; t = (0 : T-1) / fs; rng(1);
%   s = [sin(2*pi*1.2*t); zeros(1, T)];
%   s(2, 2001 : 2500) = randn(1, 500);
%   x = [1 0.5; 0.8 -1; 0.3 0.7] * s + 0.05 * randn(3, T);
%   [y, W, A, B, C, lambda] = nsca(x, 2001 : 2500, 1 : T);
%   plot(t, y(1, :));       % the transient source is the first component
%
% References:
%   1- R. Sameni, C. Jutten, and M. B. Shamsollahi, "A deflation procedure
%      for subspace decomposition," IEEE Transactions on Signal Processing,
%      vol. 58, no. 4, pp. 2363-2374, 2010. doi: 10.1109/tsp.2009.2037353
%   2- R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising
%      algorithm for removing electroencephalogram ocular artifacts,"
%      Journal of Neuroscience Methods, vol. 225, pp. 97-105, 2014.
%      doi: 10.1016/j.jneumeth.2014.01.024
%   3- R. Sameni, C. Jutten, and M. B. Shamsollahi, "What ICA provides for
%      ECG processing: Application to noninvasive fetal ECG extraction,"
%      Proc. IEEE International Symposium on Signal Processing and
%      Information Technology (ISSPIT), pp. 656-661, 2006, doi:10.1109/ISSPIT.2006.270882.
%
% Revision History:
%   2014: First release.
%   2023: Renamed from deprecated version NSCA.
%   2026: Renamed nsca (nonstationary_component_analysis remains as an
%       alias). Deterministic signs of the components (the entry of largest
%       magnitude of each separating vector is positive), so that MATLAB and
%       Python give identical results. Shared generalized eigenvalue
%       decomposition gevd_spd (C regularized when it is not positive
%       definite; results unchanged otherwise). New input legacy (the
%       implementation before 2026); the deprecated NSCA calls nsca with
%       legacy = true.
%
% Authors:
%   Reza Sameni, 2014-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 'COV';
end
if nargin > 4 && ~isempty(varargin{2})
    legacy = varargin{2};
    if ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
        error('nsca:legacy', 'legacy must be a logical scalar.');
    end
else
    legacy = false;
end

% Second-order statistics of the window of interest (B) and of the reference
% window (C)
switch mode
    case 'COV' % covariance
        B = cov(x(:, I)');
        C = cov(x(:, J)');
    case 'SYMM-COV' % artificially symmetrized covariance. See ref. [3]
        B = cov([x(:, I), -x(:, I)]');
        C = cov([x(:, J), -x(:, J)]');
    case 'CORR' % correlation
        B = x(:, I) * x(:, I)' / length(I);
        C = x(:, J) * x(:, J)' / length(J);
    otherwise
        error('Undefined mode');
end

% Symmetrize against rounding, as required by the symmetric GEVD
C = (C + C') / 2;
B = (B + B') / 2;

if legacy % implementation before 2026
    % Cholesky-based GEVD of (B, C), without regularization of C
    [V, D] = eig(B, C, 'chol');

    % Sort eigenvalues in descending order
    D_diag = diag(D);
    [lambda, II] = sort(D_diag, 'descend');

    % Separating vectors as rows of W
    W = V(:, II)';

    % Deterministic signs (eigenvectors are defined up to a sign): the entry of
    % largest magnitude of each row of W is positive
    [~, imax] = max(abs(W), [], 2);
    W = W .* sign(W(sub2ind(size(W), (1:size(W, 1))', imax)));
    A = pinv(W);

    % Components; real() guards against a complex QZ fallback of eig
    y = real(W * x);
    return
end

% Generalized eigenvalue decomposition of (B, C), C regularized if it is not
% positive definite, descending eigenvalues, deterministic signs (the entry of
% largest magnitude of each row of W is positive)
[W, lambda] = gevd_spd(B, C, true);
A = pinv(W);

% Components
y = W * x;
