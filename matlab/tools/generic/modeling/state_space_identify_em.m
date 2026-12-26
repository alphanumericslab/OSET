function [H, Q, R, s, loglik] = state_space_identify_em(x, A, H0, Q0, R0, n_iter, estimate_q, tol, X0, P0)
% state_space_identify_em - Observation matrix and noise covariances of a linear state-space model with known dynamics, by expectation-maximization (EM).
%
%   The model is
%
%       s(k+1) = A s(k) + w(k),   cov(w) = Q,
%       x(k)   = H s(k) + v(k),   cov(v) = R,
%
%   with a known transition matrix A (for example sources with presumed AR
%   dynamics) and Gaussian white noises. The unknown observation (mixing)
%   matrix H, the observation noise covariance R and, on request, the
%   diagonal of Q are the maximum-likelihood estimates given the
%   observations x. Each iteration runs a Kalman smoother with the current
%   parameters (E-step: the states, their covariances and lag-one
%   covariances given all the samples) and then maximizes the expected
%   log-likelihood in closed form (M-step):
%
%       H = (sum_k x(k) E{s(k)}') (sum_k E{s(k) s(k)'})^-1,
%       R = (sum_k x(k) x(k)' - H sum_k E{s(k)} x(k)') / T,
%       Q_ii = (sum_k E{(s(k+1) - A s(k)) (s(k+1) - A s(k))'})_ii / (T - 1).
%
%   The log-likelihood of the observations never decreases from one
%   iteration to the next.
%
% Syntax:
%   [H, Q, R, s, loglik] = state_space_identify_em(x, A, H0, Q0, R0)
%   [H, Q, R, s, loglik] = state_space_identify_em(x, A, H0, Q0, R0, n_iter, estimate_q, tol, X0, P0)
%
% Inputs:
%   x: Observations (N channels x T samples; any units), zero-mean (the
%       model has no constant term), without NaN. A vector (row or column)
%       is one channel.
%   A: State transition matrix (M x M).
%   H0: Initial observation matrix (N x M; units of x per unit of state).
%   Q0: Process noise covariance (M x M; squared units of the states): its
%       value when estimate_q is false, its initial value otherwise.
%   R0: Initial observation noise covariance (N x N, positive definite;
%       squared units of x).
%   n_iter (optional): Maximum number of EM iterations, >= 1. Default 100.
%   estimate_q (optional): Also estimate the variances of the process
%       noise; Q is then diagonal (the off-diagonal entries of Q0 are used
%       in the first E-step only). Default false.
%   tol (optional): The iterations stop when the log-likelihood increases
%       by less than tol times its magnitude. Default 1e-7.
%   X0 (optional): Mean of the first state (M values). Default ([]): zeros.
%   P0 (optional): Covariance of the first state: a scalar (times the
%       identity) or an M x M matrix. Default ([]): 1e4 * trace(Q0) / M
%       times the identity, a prior that is broad relative to the process
%       noise.
%
% Outputs:
%   H: Estimated observation matrix (N x M).
%   Q: Process noise covariance (M x M): Q0, or the estimated diagonal
%       matrix.
%   R: Estimated observation noise covariance (N x N, symmetric).
%   s: Smoothed states with the returned parameters (M x T).
%   loglik: Log-likelihood of the observations with the parameters at the
%       start of each iteration, followed by that of the returned
%       parameters (row vector, number of iterations done + 1).
%
% Notes:
%   - The states are identified up to what the known A leaves free: for a
%     diagonal A with distinct entries and a fixed Q, each column of H up to
%     its sign. The scales of H and Q are not separately identifiable (H s
%     is unchanged when a state is scaled and its column divided), so with
%     estimate_q the scale of each state follows the starting point.
%   - EM converges linearly and can need hundreds of iterations at a low
%     signal-to-noise ratio: check that loglik has settled, and start from a
%     good H0 (for example the mixing matrix of a source separation).
%   - A zero Q0 or R0 gives a warning ('state_space_identify_em:zeroQ',
%     'state_space_identify_em:zeroR'): with Q0 = 0 the states are
%     deterministic, and with R0 = 0 the first E-step is singular.
%   - Errors: 'state_space_identify_em:size' (sizes of A, H0, Q0, R0, X0 or
%     P0), 'state_space_identify_em:x' (NaN or Inf, or fewer than two
%     samples), 'state_space_identify_em:n_iter'.
%   - The Python state_space_identify_em gives the same results.
%
% Example:
%   % Mixing matrix of two AR(1) sources with known poles, observed on four
%   % noisy channels
%   A = diag([0.95, 0.3]); H = [1 0.5; 0.3 1; -0.7 0.8; 0.5 -0.6];
%   s = filter(1, [1 -0.95], randn(1, 2000)); s(2, :) = filter(1, [1 -0.3], randn(1, 2000));
%   x = H * s + 0.7 * randn(4, 2000);
%   [Hhat, ~, Rhat, shat, loglik] = state_space_identify_em(x, A, H + 0.3 * randn(4, 2), eye(2), eye(4), 300);
%
% References:
%   R. H. Shumway and D. S. Stoffer, "An approach to time series smoothing
%   and forecasting using the EM algorithm," Journal of Time Series
%   Analysis, vol. 3, no. 4, pp. 253-264, 1982,
%   doi:10.1111/j.1467-9892.1982.tb00349.x.
%
%   H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates
%   of linear dynamic systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450,
%   1965, doi:10.2514/3.3166.
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

fn = 'state_space_identify_em';
if nargin < 6 || isempty(n_iter), n_iter = 100; end
if nargin < 7 || isempty(estimate_q), estimate_q = false; end
if nargin < 8 || isempty(tol), tol = 1e-7; end
if nargin < 9, X0 = []; end
if nargin < 10, P0 = []; end
x = double(x);
if isvector(x)
    x = x(:)'; % a vector is one channel
end
[n, t] = size(x);
A = double(A);
m = size(A, 1);
if ~isequal(size(A), [m, m])
    error([fn ':size'], 'A should be a square matrix (M x M).');
end
H = double(H0);
if isvector(H) && numel(H) == n * m
    H = reshape(H, n, m); % a vector: one channel or one state
end
if ~isequal(size(H), [n, m])
    error([fn ':size'], 'H0 should be N x M (N channels of x, M states).');
end
Q = double(Q0);
R = double(R0);
if ~isequal(size(Q), [m, m])
    error([fn ':size'], 'Q0 should be M x M.');
end
if ~isequal(size(R), [n, n])
    error([fn ':size'], 'R0 should be N x N.');
end
if t < 2 || ~all(isfinite(x(:)))
    error([fn ':x'], 'x should have at least two samples and no NaN or Inf.');
end
if ~isscalar(n_iter) || n_iter ~= round(n_iter) || n_iter < 1
    error([fn ':n_iter'], 'n_iter should be a positive integer.');
end
if all(Q(:) == 0)
    warning([fn ':zeroQ'], [fn ': Q0 (process noise) is zero, so the filter trusts the model completely and ignores the measurements; give Q0 > 0']);
end
if all(R(:) == 0)
    warning([fn ':zeroR'], [fn ': R0 (observation noise) is zero, so the filter trusts the measurements completely and ignores the model; give R0 > 0']);
end
if isempty(X0)
    X0 = zeros(m, 1);
end
X0 = double(X0(:));
if numel(X0) ~= m
    error([fn ':size'], 'X0 should be a vector of M values.');
end
if isempty(P0)
    P0 = 1e4 * trace(Q) / m * eye(m); % broad prior relative to the process noise
elseif isscalar(P0)
    P0 = double(P0) * eye(m);
elseif ~isequal(size(P0), [m, m])
    error([fn ':size'], 'P0 should be a scalar or an M x M matrix.');
end

Sxx = x * x';
loglik = zeros(1, 0);
for it = 1 : n_iter
    % E-step: moments of the states given all the samples and the current parameters
    [s, Ps, P_lag, ll] = kalman_smoother(x, A, H, Q, R, X0, P0);
    loglik(end + 1) = ll; %#ok<AGROW>
    if it > 1 && loglik(end) - loglik(end - 1) < tol * abs(loglik(end))
        return % settled: s and ll belong to the current parameters
    end

    % M-step: regression of the observations on the states, with the state uncertainty
    Sss = s * s' + sum(Ps, 3);
    Sxs = x * s';
    H = (Sss.' \ Sxs.').';
    R = (Sxx - H * Sxs') / t;
    R = (R + R') / 2;
    if estimate_q
        % Power of the innovations s(k+1) - A s(k), from the moments of successive states
        S11 = s(:, 2 : end) * s(:, 2 : end)' + sum(Ps(:, :, 2 : end), 3);
        S00 = s(:, 1 : end - 1) * s(:, 1 : end - 1)' + sum(Ps(:, :, 1 : end - 1), 3);
        S10 = s(:, 2 : end) * s(:, 1 : end - 1)' + sum(P_lag(:, :, 1 : end - 1), 3);
        q = diag(S11 - S10 * A' - A * S10' + A * S00 * A') / (t - 1);
        Q = diag(max(q, eps)); % variances stay positive
    end
end

% States and likelihood of the last estimates
[s, ~, ~, ll] = kalman_smoother(x, A, H, Q, R, X0, P0);
loglik(end + 1) = ll;
end

function [Xs, Ps, P_lag, ll] = kalman_smoother(x, A, H, Q, R, X0, P0)
% Kalman smoother of the linear model: smoothed states, their covariances, the lag-one covariances
% Cov(s(k+1), s(k) | all samples) and the log-likelihood of the observations
[n, t] = size(x);
m = size(A, 1);
Xbar = zeros(m, t);
Xhat = zeros(m, t);
Pbar = zeros(m, m, t);
Phat = zeros(m, m, t);
P_lag = zeros(m, m, t);
X = X0;
P = P0;
ll = -0.5 * n * t * log(2 * pi);
for k = 1 : t
    Xbar(:, k) = X;
    Pbar(:, :, k) = P;

    % Innovation, its covariance and its Gaussian log-likelihood
    S = H * P * H' + R;
    S = (S + S') / 2;
    e = x(:, k) - H * X;
    ll = ll - 0.5 * (e' * (S \ e) + log_det(S));

    % Measurement update
    K = (S \ (H * P))';
    X = X + K * e;
    P = P - K * S * K';
    P = (P + P') / 2; % symmetric against rounding
    Xhat(:, k) = X;
    Phat(:, :, k) = P;

    % Prediction of the next sample
    X = A * X;
    P = A * P * A' + Q;
end

% Rauch-Tung-Striebel smoother (backward pass)
Xs = Xhat;
Ps = Phat;
for k = t - 1 : -1 : 1
    G = (Pbar(:, :, k + 1).' \ (Phat(:, :, k) * A').').';
    Xs(:, k) = Xhat(:, k) + G * (Xs(:, k + 1) - Xbar(:, k + 1));
    Pk = Phat(:, :, k) - G * (Pbar(:, :, k + 1) - Ps(:, :, k + 1)) * G';
    Ps(:, :, k) = (Pk + Pk') / 2;
end

% Lag-one covariances Ps(k+1) J(k)', with the smoother gain J(k) = Phat(k) A' Pbar(k+1)^-1
for k = 1 : t - 1
    P_lag(:, :, k) = Ps(:, :, k + 1) * (Pbar(:, :, k + 1) \ (A * Phat(:, :, k)));
end
end

function v = log_det(S)
% Logarithm of the magnitude of the determinant, from the LU factors (no overflow)
[~, U] = lu(S);
v = sum(log(abs(diag(U))));
end
