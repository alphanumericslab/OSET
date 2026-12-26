function [y, W, A] = sobi(x, n_lags, max_sweeps, tol)
% sobi - Second-order blind identification (SOBI) of temporally colored, mutually uncorrelated sources.
%
%   The observations are modeled as an instantaneous mixture x(t) = A s(t)
%   of mutually uncorrelated sources with different autocorrelations. The
%   data are whitened with their covariance; the covariances of the whitened
%   data at the lags 1..n_lags, which an orthogonal matrix makes diagonal
%   for such sources, are symmetrized and jointly diagonalized by Jacobi
%   rotations with closed-form angles (Cardoso and Souloumiac). Only
%   second-order statistics are used, so Gaussian sources are separable; the
%   sources are identifiable when no two of them have proportional
%   autocorrelations over the lags. AMUSE is the special case of a single
%   lag.
%
% Syntax:
%   [y, W, A] = oset_sobi.sobi(x)
%   [y, W, A] = oset_sobi.sobi(x, n_lags, max_sweeps, tol)
%
% Inputs:
%   x: Observations (channels x samples; any units). The channel means are
%       removed.
%   n_lags (optional): Number of lags (samples): the lags 1..n_lags are
%       used; 1 <= n_lags < samples. Default 10.
%   max_sweeps (optional): Maximum number of Jacobi sweeps over all the
%       channel pairs (>= 1). Default 100.
%   tol (optional): Rotations whose sine is below tol (unitless) are
%       skipped; the iteration stops after a sweep without a rotation.
%       Default 1e-10.
%
% Outputs:
%   y: Components (channels x samples; unitless, unit variance),
%       y = W (x - mean(x, 2)), ranked by decreasing mean autocorrelation
%       over the lags 1..n_lags (the slowest components first).
%   W: Separating matrix (channels x channels; inverse units of x), one
%       separating vector per row; the entry of largest magnitude of each
%       row is positive.
%   A: Mixing matrix (channels x channels; units of x), the inverse of W.
%
% Notes:
%   - Errors: 'sobi:input' (x is not a matrix with at least two samples),
%     'sobi:n_lags', 'sobi:max_sweeps' (out of range), 'sobi:rank' (linearly
%     dependent channels: reduce the dimension first).
%
% Licence:
%   Third-party algorithm: SOBI is the method of A. Belouchrani,
%   K. Abed-Meraim, J.-F. Cardoso and E. Moulines (1997), with the Jacobi
%   joint diagonalization of J.-F. Cardoso and A. Souloumiac (1996). This
%   code is an independent implementation of the published method, not a
%   port of a SOBI program; BSD 3-Clause licence, copyright 2026, Reza
%   Sameni and Christian Jutten (see LICENSE in third_party/sobi/oset-port).
%   It is kept under that licence and called by the OSET function sobi.
%
% References:
%   A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, and E. Moulines, "A blind
%   source separation technique using second-order statistics," IEEE
%   Transactions on Signal Processing, vol. 45, no. 2, pp. 434-444, 1997,
%   doi:10.1109/78.554307.
%
%   J.-F. Cardoso and A. Souloumiac, "Jacobi angles for simultaneous
%   diagonalization," SIAM Journal on Matrix Analysis and Applications,
%   vol. 17, no. 1, pp. 161-164, 1996, doi:10.1137/S0895479893259546.
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, E. Moulines, 1997: method
%   Reza Sameni, 2026: implementation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(n_lags), n_lags = 10; end
if nargin < 3 || isempty(max_sweeps), max_sweeps = 100; end
if nargin < 4 || isempty(tol), tol = 1e-10; end
x = double(x);
[m, n] = size(x);
if ~ismatrix(x) || n < 2
    error('sobi:input', 'x must be a matrix of channels x samples, with at least two samples.');
end
is_integer = @(v) isnumeric(v) && isscalar(v) && isreal(v) && v == round(v);
if ~is_integer(n_lags) || n_lags < 1 || n_lags >= n
    error('sobi:n_lags', 'n_lags must be a positive integer smaller than the number of samples (%d).', n);
end
if ~is_integer(max_sweeps) || max_sweeps < 1
    error('sobi:max_sweeps', 'max_sweeps must be a positive integer.');
end
n_lags = double(n_lags);
x = x - mean(x, 2);

% Whitening: the sources become an unknown rotation of z
c = x * x' / n;
[e, d] = eig((c + c') / 2, 'vector');
[d, by_size] = sort(d);
e = e(:, by_size);
if d(1) <= d(end) * eps * m
    error('sobi:rank', 'The channels are linearly dependent: reduce the dimension first.');
end
whitener = (e ./ sqrt(d')) * e';
z = whitener * x;

% Lagged covariances of the whitened data, all diagonalized by this rotation
ms = zeros(m, m, n_lags);
for k = 1 : n_lags
    c = z(:, k + 1 : n) * z(:, 1 : n - k)' / (n - k);

    % Symmetrized, as the covariances of uncorrelated sources are diagonal and hence symmetric
    ms(:, :, k) = (c + c') / 2;
end
[v, ms] = joint_diagonalization(ms, max_sweeps, tol);

% Slowest components first: the diagonals are the autocorrelations of the components
autocorr = zeros(1, m);
for i = 1 : m
    autocorr(i) = mean(ms(i, i, :));
end
[~, order] = sort(autocorr, 'descend');

% Separating matrix for the original data: whitening, then rotation
W = v(:, order)' * whitener;

% Deterministic signs: the entry of largest magnitude of each row is positive
[~, col] = max(abs(W), [], 2);
W = W .* sign(W(sub2ind([m, m], (1 : m)', col)));
y = W * x;
A = inv(W);
end

function [v, ms] = joint_diagonalization(ms, max_sweeps, tol)
% Orthogonal V making every V' * M * V as diagonal as possible (Jacobi rotations)
n = size(ms, 1);
v = eye(n);
for sweep = 1 : max_sweeps
    rotated = false;
    for p = 1 : n - 1
        for q = p + 1 : n
            % Closed-form angle: dominant eigenvector of the 2 x 2 Gram matrix of the pair
            g = [squeeze(ms(p, p, :) - ms(q, q, :)), squeeze(ms(p, q, :) + ms(q, p, :))];
            gram = g' * g;
            [vec, val] = eig((gram + gram') / 2, 'vector');
            [~, top] = max(val);
            a = vec(1, top);
            b = vec(2, top);
            if a < 0
                a = -a;
                b = -b;
            end
            c = sqrt((a + 1) / 2);
            s = b / sqrt(2 * (a + 1));
            if abs(s) > tol
                rotated = true;

                % Rotate the pair in every matrix, and accumulate the rotation
                r = [c, -s; s, c];
                for k = 1 : size(ms, 3)
                    ms(:, [p, q], k) = ms(:, [p, q], k) * r;
                    ms([p, q], :, k) = r' * ms([p, q], :, k);
                end
                v(:, [p, q]) = v(:, [p, q]) * r;
            end
        end
    end
    if ~rotated
        break
    end
end
end
