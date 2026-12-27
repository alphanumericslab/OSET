function [Xhat, Xsmooth, Phat, Psmooth, innovations] = state_space_filter_ekf(y, f, h, jac_f, jac_h, X0, P0, Q, R, u, alpha, gamma, r_adapt_wlen, state_bounds)
% state_space_filter_ekf - Extended Kalman filter (EKF) and fixed-interval smoother (EKS) of a general state-space model.
%
%   The model is
%
%       X(k+1) = f(X(k), u(k), k) + B(k) w(k),      cov(w) = Q,
%       y(k)   = h(X(k), u(k), k) + D(k) v(k),      cov(v) = R,
%
%   with white, zero-mean, mutually uncorrelated noises w and v. At every
%   sample the observation function is linearized around the predicted
%   state (C = dh/dX), the state is corrected by the Kalman gain (covariance
%   in the Joseph form, which stays symmetric and positive semidefinite),
%   and the state function is linearized around the corrected state
%   (A = df/dX) for the prediction of the next sample. A backward
%   Rauch-Tung-Striebel pass then gives the estimates from all the samples.
%   With matrices in place of the functions (f = A, h = C) the model is
%   linear and the function is the standard Kalman filter and smoother.
%
%   Channels with a NaN observation are left out of the correction of that
%   sample (a sample with no observation is predicted only), so gaps are
%   bridged by the model.
%
% Syntax:
%   [Xhat, Xsmooth, Phat, Psmooth, innovations] = state_space_filter_ekf(y, f, h, jac_f, jac_h, X0, P0, Q, R)
%   [Xhat, Xsmooth, Phat, Psmooth, innovations] = state_space_filter_ekf(y, f, h, jac_f, jac_h, X0, P0, Q, R, u, alpha, gamma, r_adapt_wlen, state_bounds)
%
% Inputs:
%   y: Observations (N channels x T samples; any units). A vector (row or
%       column) is one channel. NaN marks a missing observation.
%   f: State function handle, Xnext = f(X, u, k) (M x 1), or the M x M
%       matrix A of a linear model. X is the state (M x 1), u the input of
%       the sample (U x 1) or [], and k the 1-based sample index.
%   h: Observation function handle, y = h(X, u, k) (noise-free observation,
%       N x 1), or the N x M matrix C of a linear model.
%   jac_f: Function handle, [A, B] = jac_f(X, u, k): the derivatives of the
%       state function with respect to the state (M x M) and to the process
%       noise (M x L; the identity for additive noise). [] when f is a
%       matrix (A = f, B = identity).
%   jac_h: Function handle, [C, D] = jac_h(X, u, k): the derivatives of the
%       observation function with respect to the state (N x M) and to the
%       observation noise (N x J; the identity for additive noise). [] when
%       h is a matrix (C = h, D = identity).
%   X0: Initial state (M values; units of the states): the prediction of
%       the first sample.
%   P0: Covariance of X0: a scalar (times the identity) or an M x M matrix
%       (products of the units of the states). A large P0 (relative to the
%       squared states) makes the prior uninformative.
%   Q: Process noise covariance (L x L, or a scalar times the identity).
%   R: Observation noise covariance (J x J, or a scalar times the identity;
%       squared units of y for additive noise). Its initial value when it is
%       adapted (gamma < 1).
%   u (optional): Known inputs (U x T, one column per sample; a vector is
%       one input). Default ([]): the functions receive u = [].
%   alpha (optional): Forgetting factor, 0 < alpha <= 1. Below 1 the past
%       samples are discounted: the gain is computed with alpha R and the
%       corrected covariance is divided by alpha. Default 1 (the standard
%       filter).
%   gamma (optional): Adaptation rate of the observation noise covariance,
%       0 < gamma <= 1. Below 1, after each fully observed sample
%       R <- gamma R + (1 - gamma) S, with S the mean outer product z z' of
%       the last r_adapt_wlen fully observed innovations e, each referred to
%       the noise v with the D of its own sample, z = D^-1 e (D must then be
%       square and invertible, and may change along the record). Default 1
%       (fixed R).
%   r_adapt_wlen (optional): Number of innovations averaged for the
%       adaptation of R (samples); required when gamma < 1, unused
%       otherwise. Default [].
%   state_bounds (optional): Lower and upper bounds of the states (M x 2;
%       -Inf or Inf for none), to which the filtered and smoothed estimates
%       are clipped (for example nonnegative concentrations). Default ([]):
%       no bounds.
%
% Outputs:
%   Xhat: Filtered states (M x T; units of the states): estimates from the
%       samples up to k.
%   Xsmooth: Smoothed states (M x T): estimates from all the samples.
%   Phat: Covariances of the filtered states (M x M x T).
%   Psmooth: Covariances of the smoothed states (M x M x T).
%   innovations: Innovations y(k) - h(predicted state) (N x T; units of y);
%       NaN where the observation is missing.
%
% Notes:
%   - A Q or R of zero (all entries) gives a warning (not an error;
%     'state_space_filter_ekf:zeroQ', 'state_space_filter_ekf:zeroR'): with
%     Q = 0 the states evolve deterministically (apart from the known
%     inputs) and the measurements only correct the initial uncertainty P0
%     (the gain tends to zero, unless the model is unstable); with R = 0 the
%     measurements are taken as exact.
%   - The adapted R is the average of the outer products of the innovations
%     referred to v, whose expected value is R + D^-1 C P C' D^-T (the
%     prediction error included), so it is biased upward by the second term.
%   - The EKF is a first-order approximation: the covariances are those of
%     the linearized model, and the filter can diverge when the initial
%     state is far from the truth or the functions are strongly nonlinear
%     over the uncertainty of the state. With alpha < 1 or state bounds the
%     covariances are no longer the exact ones of the linearized model. The
%     smoother gain uses the pseudo-inverse of the predicted covariance, so
%     states without process noise are accepted.
%   - Errors: 'state_space_filter_ekf:X0', ':P0', ':alpha', ':gamma',
%     ':r_adapt_wlen', ':noise' (Q or R not a scalar or a square matrix, or
%     not matching a noise Jacobian), ':u', ':state_bounds', ':model' (a
%     missing Jacobian, or a matrix or returned value of the wrong size).
%   - The Python state_space_filter_ekf gives the same results (its
%     functions receive the 0-based sample index, and None for a missing u).
%
% Example:
%   % Kalman smoother of a random walk observed in white noise (linear
%   % model given by matrices); the missing sample is filled by the model
%   y = [0 1 NaN 3 4];
%   [Xhat, Xsmooth] = state_space_filter_ekf(y, 1, 1, [], [], 0, 1e6, 1, 1e-6);
%   round(Xsmooth, 3)   % 0 1 2 3 4
%
% References:
%   B. D. O. Anderson and J. B. Moore, Optimal Filtering, Prentice-Hall,
%   1979.
%
%   R. Sameni, "Model-based prediction and optimal control of pandemics by
%   non-pharmaceutical interventions," IEEE Journal of Selected Topics in
%   Signal Processing, vol. 16, no. 2, 2022, doi:10.1109/JSTSP.2021.3129118
%   (an application of this filter to a nonlinear epidemic model).
%
%   H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates
%   of linear dynamic systems," AIAA Journal, vol. 3, no. 8, pp. 1445-1450,
%   1965, doi:10.2514/3.3166.
%
% Revision History:
%   2026 (v5.1.0): First version.
%   2026 (v5.1.1): Adaptation of R: each innovation is referred to the
%       observation noise with the D of its own sample. Help and warning
%       text of a zero Q or R corrected.
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

fn = 'state_space_filter_ekf';
if nargin < 10, u = []; end
if nargin < 11 || isempty(alpha), alpha = 1; end
if nargin < 12 || isempty(gamma), gamma = 1; end
if nargin < 13, r_adapt_wlen = []; end
if nargin < 14, state_bounds = []; end
y = double(y);
if isvector(y)
    y = y(:)'; % a vector is one channel
end
[N, T] = size(y);
X = double(X0(:));
M = numel(X);
if M == 0
    error([fn ':X0'], 'X0 should be a vector of M >= 1 states.');
end
if isscalar(P0)
    P = double(P0) * eye(M);
elseif isequal(size(P0), [M, M])
    P = double(P0);
else
    error([fn ':P0'], 'P0 should be a scalar or an M x M matrix (M = the number of states in X0).');
end
if ~(alpha > 0 && alpha <= 1)
    error([fn ':alpha'], 'alpha (forgetting factor) should be in (0, 1].');
end
if ~(gamma > 0 && gamma <= 1)
    error([fn ':gamma'], 'gamma (adaptation rate of R) should be in (0, 1].');
end
if gamma < 1
    if isempty(r_adapt_wlen) || ~isscalar(r_adapt_wlen) || r_adapt_wlen ~= round(r_adapt_wlen) || r_adapt_wlen < 1
        error([fn ':r_adapt_wlen'], 'r_adapt_wlen (a positive integer number of samples) is required when gamma < 1.');
    end
    recent = zeros(N, 0); % the last r_adapt_wlen fully observed innovations, referred to v
end
if ~isempty(Q) && all(Q(:) == 0)
    warning([fn ':zeroQ'], [fn ': Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0']);
end
if ~isempty(R) && all(R(:) == 0)
    warning([fn ':zeroR'], [fn ': R (observation noise) is zero, so the measurements are taken as exact; give R > 0']);
end
Q = double(Q);
R = double(R);
if ~ismatrix(Q) || ~ismatrix(R) || size(Q, 1) ~= size(Q, 2) || size(R, 1) ~= size(R, 2) || isempty(Q) || isempty(R)
    error([fn ':noise'], 'Q and R should be scalars or square matrices.');
end
if ~isempty(u)
    u = double(u);
    if size(u, 2) ~= T && size(u, 1) == T
        u = u.'; % a column vector is one input
    end
    if size(u, 2) ~= T
        error([fn ':u'], 'u should have one column per sample of y.');
    end
end
if ~isempty(state_bounds)
    state_bounds = double(state_bounds);
    if ~isequal(size(state_bounds), [M, 2]) || any(state_bounds(:, 1) > state_bounds(:, 2))
        error([fn ':state_bounds'], 'state_bounds should be an M x 2 matrix of lower and upper bounds (lower <= upper).');
    end
end

% A linear model given by its matrices: constant Jacobians, additive noises
linear_f = ~isa(f, 'function_handle');
linear_h = ~isa(h, 'function_handle');
if linear_f
    A_lin = double(f);
    if ~isequal(size(A_lin), [M, M])
        error([fn ':model'], 'The matrix f should be M x M (M = the number of states in X0).');
    end
elseif isempty(jac_f)
    error([fn ':model'], 'jac_f is required when f is a function.');
end
if linear_h
    C_lin = double(h);
    if ~isequal(size(C_lin), [N, M])
        error([fn ':model'], 'The matrix h should be N x M (N channels of y, M states in X0).');
    end
elseif isempty(jac_h)
    error([fn ':model'], 'jac_h is required when h is a function.');
end

Xbar = zeros(M, T);
Xhat = zeros(M, T);
Pbar = zeros(M, M, T);
Phat = zeros(M, M, T);
As = zeros(M, M, T);
innovations = nan(N, T);
I = eye(M);
for k = 1 : T
    if isempty(u), uk = []; else, uk = u(:, k); end
    Xbar(:, k) = X;
    Pbar(:, :, k) = P;

    % Measurement update with the channels observed at this sample
    obs = isfinite(y(:, k));
    if any(obs)
        % Observation model linearized around the predicted state
        if linear_h
            C = C_lin; D = eye(N); yp = C_lin * X;
        else
            [C, D] = jac_h(X, uk, k);
            C = as_matrix(C, N, 'The state Jacobian of h', fn);
            D = as_matrix(D, N, 'The noise Jacobian of h', fn);
            if size(C, 2) ~= M
                error([fn ':model'], 'The state Jacobian of h should be N x M.');
            end
            yp = double(h(X, uk, k));
            yp = yp(:);
            if numel(yp) ~= N
                error([fn ':model'], 'h should return one value per channel of y.');
            end
        end
        innovations(obs, k) = y(obs, k) - yp(obs);
        Rk = noise_cov(D, R, 'R', fn);
        C = C(obs, :); Rk = Rk(obs, obs); e = innovations(obs, k);

        % Kalman gain; alpha < 1 weights the new sample more than the past
        K = (P * C') / (C * P * C' + alpha * Rk);
        X = clip(X + K * e, state_bounds);

        % Joseph form of the corrected covariance, for the prior P / alpha
        IKC = I - K * C;
        P = IKC * P * IKC' / alpha + K * Rk * K';
        P = (P + P') / 2; % symmetric against rounding

        % R follows the power of the recent innovations of the fully observed samples, each referred to the
        % noise v with the D of its own sample
        if gamma < 1 && all(obs)
            if size(D, 1) ~= size(D, 2)
                error([fn ':noise'], 'The adaptation of R (gamma < 1) needs a square noise Jacobian of h.');
            end
            recent = [recent(:, max(1, size(recent, 2) - r_adapt_wlen + 2) : end), D \ e];
            S = recent * recent' / size(recent, 2);
            if isscalar(R) && N > 1
                R = R * eye(N); % the scalar becomes a matrix once adapted
            end
            R = gamma * R + (1 - gamma) * S;
        end
    end
    Xhat(:, k) = X;
    Phat(:, :, k) = P;

    % Time update: state function linearized around the corrected state
    if linear_f
        A = A_lin; B = I; Xn = A_lin * X;
    else
        [A, B] = jac_f(X, uk, k);
        A = as_matrix(A, M, 'The state Jacobian of f', fn);
        B = as_matrix(B, M, 'The noise Jacobian of f', fn);
        if size(A, 2) ~= M
            error([fn ':model'], 'The state Jacobian of f should be M x M.');
        end
        Xn = double(f(X, uk, k));
        Xn = Xn(:);
        if numel(Xn) ~= M
            error([fn ':model'], 'f should return one value per state.');
        end
    end
    As(:, :, k) = A;
    X = clip(Xn, state_bounds);
    P = A * P * A' + noise_cov(B, Q, 'Q', fn);
    P = (P + P') / 2;
end

% Backward pass: each estimate is corrected by the smoothed change of the next state
Xsmooth = Xhat;
Psmooth = Phat;
for k = T - 1 : -1 : 1
    G = Phat(:, :, k) * As(:, :, k)' * sym_pinv(Pbar(:, :, k + 1));
    Xsmooth(:, k) = clip(Xhat(:, k) + G * (Xsmooth(:, k + 1) - Xbar(:, k + 1)), state_bounds);
    Ps = Phat(:, :, k) + G * (Psmooth(:, :, k + 1) - Pbar(:, :, k + 1)) * G';
    Psmooth(:, :, k) = (Ps + Ps') / 2;
end
end

function Pi = sym_pinv(P)
% Pseudo-inverse of a symmetric positive semidefinite matrix, from its eigenvalues (those below size * eps times
% the largest are taken as zero)
[V, d] = eig((P + P') / 2, 'vector');
keep = d > size(P, 1) * eps * max(max(d), 0);
Pi = (V(:, keep) ./ d(keep)') * V(:, keep)';
end

function S = noise_cov(G, S, name, fn)
% Covariance of G w; a scalar covariance is that of independent noises of equal variance
if isscalar(S)
    S = S * (G * G');
elseif size(G, 2) ~= size(S, 1)
    error([fn ':noise'], 'The noise Jacobian has %d columns but %s is %d x %d.', size(G, 2), name, size(S, 1), size(S, 1));
else
    S = G * S * G';
end
end

function v = as_matrix(v, rows, name, fn)
v = double(v);
if size(v, 1) ~= rows
    if mod(numel(v), rows) ~= 0
        error([fn ':model'], '%s should have %d rows.', name, rows);
    end
    v = reshape(v.', [], rows).'; % row-major, as the Python reshape
end
end

function v = clip(v, bounds)
if ~isempty(bounds)
    v = min(max(v, bounds(:, 1)), bounds(:, 2));
end
end
