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
%   parameters (E-step: the states and their covariances given all the
%   samples) and then maximizes the expected log-likelihood in closed form
%   (M-step):
%
%       H = (sum_k x(k) E{s(k)}') (sum_k E{s(k) s(k)'})^-1,
%       R = (sum_k x(k) x(k)' - H sum_k E{s(k)} x(k)') / T,
%       Q_ii = (sum_k E{(s(k+1) - A s(k)) (s(k+1) - A s(k))'})_ii / (T - 1).
%
%   The log-likelihood of the observations never decreases from one
%   iteration to the next. R and Q_ii are computed as sums of squares (the
%   power of the residuals plus that of their uncertainty), so they keep
%   their precision, and their sign, in any units of x and of the states.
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
%       value when estimate_q is false, its initial value otherwise (a zero
%       variance then stays zero).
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
%       noise. Required when Q0 is zero.
%
% Outputs:
%   H: Estimated observation matrix (N x M).
%   Q: Process noise covariance (M x M): Q0, or the estimated diagonal
%       matrix.
%   R: Estimated observation noise covariance (N x N, symmetric).
%   s: Smoothed states with the returned parameters (M x T).
%   loglik: Log-likelihood of the observations with the parameters at the
%       start of each iteration, followed by that of the returned
%       parameters (row vector, number of accepted iterations + 1).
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
%   - An update that lowers the log-likelihood is a loss of numerical
%     precision, not convergence: the iterations stop and the last accepted
%     parameters are returned, with their states and likelihood, and with a
%     warning ('state_space_identify_em:loglik') when the decrease is above
%     both tol times the magnitude of the log-likelihood and its rounding
%     error. This happens when the covariance of the observations becomes
%     nearly singular: linearly dependent or almost noise-free channels, for
%     which the likelihood has no maximum.
%   - A zero Q0 or R0 gives a warning ('state_space_identify_em:zeroQ',
%     'state_space_identify_em:zeroR'). With Q0 = 0 the states evolve
%     deterministically and the measurements only correct the uncertainty P0
%     of the first state, which must be given. With R0 = 0 the measurements
%     are taken as exact in the first E-step, which is singular when x has
%     more channels than states.
%   - Errors: 'state_space_identify_em:size' (sizes of A, H0, Q0, R0, X0 or
%     P0), 'state_space_identify_em:x' (NaN or Inf, or fewer than two
%     samples), 'state_space_identify_em:n_iter',
%     'state_space_identify_em:P0' (Q0 is zero and P0 is not given),
%     'state_space_identify_em:R0' (the covariance of the innovations is
%     singular with the initial parameters).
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
%   2026 (v5.1.1): R and Q are computed as sums of squares, without a floor
%       in absolute units: the estimates scale with the units of x. An
%       update that lowers the likelihood is not accepted. P0 is required
%       when Q0 is zero.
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
if isempty(X0)
    X0 = zeros(m, 1);
end
X0 = double(X0(:));
if numel(X0) ~= m
    error([fn ':size'], 'X0 should be a vector of M values.');
end
if isempty(P0)
    if all(Q(:) == 0)
        error([fn ':P0'], ['P0 is required when Q0 is zero: the states are then deterministic and their only ' ...
            'uncertainty is that of the first state.']);
    end
    P0 = 1e4 * trace(Q) / m * eye(m); % broad prior relative to the process noise
elseif isscalar(P0)
    P0 = double(P0) * eye(m);
elseif ~isequal(size(P0), [m, m])
    error([fn ':size'], 'P0 should be a scalar or an M x M matrix.');
end

if all(Q(:) == 0)
    warning([fn ':zeroQ'], [fn ': Q0 (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q0 > 0']);
end
if all(R(:) == 0)
    warning([fn ':zeroR'], [fn ': R0 (observation noise) is zero, so the measurements are taken as exact; give R0 > 0']);
end

[s, Ps, Xbar, Phat, ll] = kalman_smoother(x, A, H, Q, R, X0, P0);
if isnan(ll)
    error([fn ':R0'], ['The covariance of the innovations is singular with the initial parameters: R0 should be ' ...
        'positive definite.']);
end
loglik = ll;
for it = 1 : n_iter
    % M-step: regression of the observations on the states, with the state uncertainty; the noise covariance is the
    % power of the residuals plus that of the uncertainty of H s
    Pss = sum(Ps, 3);
    H_new = ((s * s' + Pss) \ (s * x'))';
    e = x - H_new * s;
    R_new = (e * e' + H_new * Pss * H_new') / t;
    R_new = (R_new + R_new') / 2;
    Q_new = Q;
    if estimate_q
        Q_new = diag(process_noise_power(A, Q, s, Ps, Xbar, Phat) / (t - 1));
    end

    % E-step: moments of the states given all the samples and the new parameters
    [s_new, Ps_new, Xbar_new, Phat_new, ll_new] = kalman_smoother(x, A, H_new, Q_new, R_new, X0, P0);
    increase = ll_new - ll;
    if ~(increase >= 0) % the update lowers the likelihood (or it is NaN): it is not accepted
        rounding = numel(x) * eps * max(abs(ll), numel(x)); % of a sum of numel(x) terms
        if ~(-increase <= max(tol * abs(ll), rounding))
            warning([fn ':loglik'], [fn ': the log-likelihood decreased (loss of numerical precision, for example with ' ...
                'linearly dependent or almost noise-free channels): the iterations stopped and the last accepted ' ...
                'parameters are returned']);
        end
        return
    end
    H = H_new; Q = Q_new; R = R_new;
    s = s_new; Ps = Ps_new; Xbar = Xbar_new; Phat = Phat_new; ll = ll_new;
    loglik(end + 1) = ll; %#ok<AGROW>
    if increase < tol * abs(ll)
        return % settled
    end
end
end

function [Xs, Ps, Xbar, Phat, ll] = kalman_smoother(x, A, H, Q, R, X0, P0)
% Kalman smoother of the linear model: smoothed states and their covariances, predicted states, covariances of the
% filtered states, and the log-likelihood of the observations (NaN when the covariance of an innovation is not
% positive definite)
[n, t] = size(x);
m = size(A, 1);
Xbar = zeros(m, t);
Xhat = zeros(m, t);
Pbar = zeros(m, m, t);
Phat = zeros(m, m, t);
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
    [L, failed] = chol(S, 'lower');
    if failed
        Xs = []; Ps = []; ll = NaN; % not positive definite: no likelihood
        return
    end
    v = L \ e; % normalized innovation
    ll = ll - 0.5 * (v' * v) - sum(log(diag(L)));

    % Measurement update, with the gain B' L^-1
    B = L \ (H * P);
    X = X + B' * v;
    P = P - B' * B;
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
end

function power = process_noise_power(A, Q, s, Ps, Xbar, Phat)
% Sum over k of the diagonal of E{w(k) w(k)'} given all the samples, w(k) = s(k+1) - A s(k). With F = A Phat(k) A'
% and the predicted covariance F + Q, W = Q (F + Q)^-1 and G = F (F + Q)^-1 (their sum is the identity), w(k) has the
% mean W (s(k+1) - Xbar(k+1)) and the covariance W (Ps(k+1) + F) W' + G Q G'. Every term is a square: a small
% variance is not the rounded difference of the large second moments of s(k+1) and A s(k), and it cannot be negative.
power = zeros(size(A, 1), 1);
for k = 1 : size(s, 2) - 1
    F = A * Phat(:, :, k) * A';
    F = (F + F') / 2;
    W = ((F + Q)' \ Q)';
    G = ((F + Q)' \ F)';
    w = W * (s(:, k + 1) - Xbar(:, k + 1));
    power = power + w .^ 2 + diag(W * (Ps(:, :, k + 1) + F) * W' + G * Q * G');
end
end
