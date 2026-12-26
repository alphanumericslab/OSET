function [A, eigenvalues, Q, last] = linear_dynamics_identify_ls(x, wlen, step)
% linear_dynamics_identify_ls - Time-varying linear dynamics of a multichannel signal, by least squares in a sliding window.
%
%   The signal is modeled as a first-order vector autoregressive process
%   with slowly varying coefficients,
%
%       x(n + 1) = A(n) x(n) + w(n).
%
%   In every window of wlen consecutive pairs (x(n), x(n + 1)), A is the
%   matrix that maps each sample to the next one with the least squared
%   error, and Q is the covariance of what this prediction leaves
%   unexplained. The eigenvalues of A describe the local modes: an
%   eigenvalue r exp(1j a) is a mode that oscillates at a fs / (2 pi) Hz
%   (fs: the sampling frequency in Hz) and whose amplitude is multiplied by
%   r at each sample (r < 1: decaying; r > 1: growing). This is the dynamic
%   mode decomposition of the window.
%
% Syntax:
%   [A, eigenvalues, Q, last] = linear_dynamics_identify_ls(x, wlen)
%   [A, eigenvalues, Q, last] = linear_dynamics_identify_ls(x, wlen, step)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any units), zero-mean (the
%       model has no constant term). A vector (row or column) is one channel.
%   wlen: Number of sample pairs per window (samples), more than the number
%       of channels and less than the number of samples.
%   step (optional): Shift between consecutive windows (samples), >= 1.
%       Default 1.
%
% Outputs:
%   A: Transition matrices (channels x channels x windows; unitless when
%       the channels share their units).
%   eigenvalues: Eigenvalues of each A (channels x windows, complex;
%       unitless), by decreasing magnitude; the eigenvalue of positive angle
%       comes first in a complex conjugate pair.
%   Q: Covariance of the residual w (channels x channels x windows; squared
%       units of x): E E' / (wlen - channels), with E the residuals of the
%       window.
%   last: Index of the last sample of each window (1-based, 1 x windows row
%       vector; the window holds the samples last - wlen to last).
%
% Notes:
%   - The least-squares solution is A = X1 pinv(X0), with X0 and X1 the
%     samples of the window and their successors: the minimum-norm solution
%     when the window does not excite all the channels (rank-deficient X0).
%   - Eigenvalues whose magnitudes differ by less than 1e-9 (relative) are
%     taken as equal for the ordering, so that the two members of a
%     conjugate pair always come in the same order.
%   - Errors: 'linear_dynamics_identify_ls:wlen' (not an integer between
%     the number of channels and the number of samples, both excluded),
%     'linear_dynamics_identify_ls:step' (not a positive integer).
%   - The Python linear_dynamics_identify_ls gives the same results (with
%     0-based last).
%
% Example:
%   % A decaying rotation at 0.2 rad/sample, recovered from its free response
%   A0 = 0.99 * [cos(0.2), -sin(0.2); sin(0.2), cos(0.2)];
%   x = zeros(2, 300); x(:, 1) = 1;
%   for k = 1 : 299, x(:, k + 1) = A0 * x(:, k); end
%   [A, eigenvalues] = linear_dynamics_identify_ls(x, 20, 5);
%   angle(eigenvalues(1, 1))   % 0.2
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2022-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(step)
    step = 1;
end
x = double(x);
if isvector(x)
    x = x(:)'; % a vector is one channel
end
[n, t] = size(x);
is_integer = @(v) isnumeric(v) && isscalar(v) && isreal(v) && v == round(v);
if ~is_integer(wlen) || wlen <= n || wlen >= t
    error('linear_dynamics_identify_ls:wlen', ['wlen must be an integer larger than the number of channels (%d) ' ...
        'and smaller than the number of samples (%d).'], n, t);
end
if ~is_integer(step) || step < 1
    error('linear_dynamics_identify_ls:step', 'step must be a positive integer.');
end
wlen = double(wlen);
last = wlen + 1 : double(step) : t;
A = zeros(n, n, numel(last));
Q = zeros(n, n, numel(last));
eigenvalues = complex(zeros(n, numel(last)));
for i = 1 : numel(last)
    k = last(i);
    % Each sample of the window against the previous one
    now = x(:, k - wlen + 1 : k);
    prev = x(:, k - wlen : k - 1);
    Ai = now * pinv(prev);
    A(:, :, i) = Ai;

    % What the linear prediction does not explain (n coefficients fitted per channel)
    e = now - Ai * prev;
    Q(:, :, i) = e * e' / (wlen - n);

    % Modes, from the slowest decay to the fastest
    eigenvalues(:, i) = sort_modes(eig(Ai), 1e-9);
end
end

function lam = sort_modes(lam, tol)
% Eigenvalues by decreasing magnitude; among equal magnitudes (conjugate pairs), by decreasing angle
lam = complex(lam(:));
[~, order] = sort(abs(lam), 'descend'); % stable
lam = lam(order);
mag = abs(lam);
start = 1;
for k = 2 : numel(lam) + 1
    % A group of equal magnitudes ends where the magnitude drops by more than the tolerance
    if k == numel(lam) + 1 || mag(start) - mag(k) > tol * mag(start)
        group = lam(start : k - 1);
        [~, order] = sort(angle(group), 'descend');
        lam(start : k - 1) = group(order);
        start = k;
    end
end
end
