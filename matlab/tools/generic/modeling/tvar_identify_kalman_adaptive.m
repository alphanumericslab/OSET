function [a_kf_prior, a_kf_post, a_ks, P_kf_prior, P_kf_post, P_ks, kf_gain, eta, a_kf_pred, P_kf_pred, innovations] = tvar_identify_kalman_adaptive(y, L, Q, R, gamma, innov_wlen, varargin)
% tvar_identify_kalman_adaptive - Time-varying autoregressive (TV-AR) model identification by a Kalman
%   filter and smoother.
%
%   The AR coefficients of the signal are the state of a Kalman filter: they follow independent
%   random walks, a(n+1) = a(n) + w(n) with cov(w) = Q, and each sample is observed through the
%   AR model y(n) = -[y(n-1), ..., y(n-L)] * a(n) + v(n) with var(v) = R. The forward filter
%   tracks the coefficients causally and the smoother (Rauch-Tung-Striebel) uses the whole
%   record. The observation noise variance can adapt to nonstationary signals: the innovations
%   power is averaged over the last innov_wlen samples and R is updated as
%   R <- gamma*R + (1 - gamma)*(innovations power); its ratio eta to R monitors the consistency
%   of the filter (about 1 when the model fits). Samples that are NaN, or whose regressor
%   contains NaN, are skipped (no measurement update). Typical uses: tracking the spectral
%   content of nonstationary biosignals (EEG, HRV, ECG noise) through their TV-AR coefficients.
%
% Syntax:
%   [a_kf_prior, a_kf_post, a_ks, P_kf_prior, P_kf_post, P_ks, kf_gain, eta, a_kf_pred, P_kf_pred, innovations] = tvar_identify_kalman_adaptive(y, L, Q, R, gamma, innov_wlen)
%   [...] = tvar_identify_kalman_adaptive(y, L, Q, R, gamma, innov_wlen, mode, predict_forward)
%   [...] = tvar_identify_kalman_adaptive(y, L, Q, R, gamma, innov_wlen, mode, predict_forward, X0, P0)
%
% Inputs:
%   y: Signal (vector of length T, row or column; NaN for missing samples; any
%       amplitude unit).
%   L: Order of the AR model (number of coefficients).
%   Q: Process noise covariance of the coefficient random walks: a scalar (Q * eye(L),
%       independent random walks) or an L x L matrix (required). The coefficients have no
%       units, so Q is chosen by the caller, for example from the expected change of the
%       coefficients per sample (Q = 0: a constant AR model, fitted by recursive least squares;
%       it gives the zero-Q warning below).
%   R: Observation noise variance (the variance of the AR innovations; units of y^2; [] for
%       the default var(y)).
%   gamma: Adaptation factor of R, 0 <= gamma <= 1 (1: no adaptation; [] for the default 1).
%   innov_wlen: Window length of the innovations power monitor and of the
%       adaptation of R (samples; required).
%   mode (optional): Unused; kept for the argument order of arma_filter_kalman.
%   predict_forward (optional): Number of steps of the forward prediction outputs. Default: 1.
%   X0 (optional): Initial AR coefficients, a vector of length L (without the leading 1).
%       Default ([]): zeros(L, 1).
%   P0 (optional): Initial covariance of the coefficients: a scalar (P0 * eye(L)) or an L x L
%       matrix. Default ([]): 1e4 * max_k nchoosek(L, k)^2 * eye(L). The coefficients of a
%       stable AR(L) polynomial satisfy |a_k| <= nchoosek(L, k), so the default prior standard
%       deviation is 100 times the largest coefficient of any stable model: uninformative, and
%       independent of Q and of the signal's scale.
%   A given Q (all entries) or R of zero gives a warning (not an error): with Q = 0 the states
%   evolve deterministically and the measurements only correct the initial uncertainty P0 (the
%   gain tends to zero, unless the model is unstable); with R = 0 the measurements are taken as
%   exact. The adapted R may become zero internally without a warning. Q = 0 given on purpose is
%   the supported recursive-least-squares mode (a constant AR model, see Q): there the zero-Q
%   warning is expected, a reminder that the coefficients cannot track changes; silence it with
%   warning('off', 'tvar_identify_kalman_adaptive:zeroQ').
%
% Outputs:
%   a_kf_prior: A priori (one-step-ahead predicted) coefficients, L x T.
%   a_kf_post: A posteriori (filtered) coefficients, L x T.
%   a_ks: Smoothed coefficients, L x T.
%   P_kf_prior, P_kf_post, P_ks: Error covariance matrices of the a priori, a posteriori and
%       smoothed coefficients, L x L x T.
%   kf_gain: Kalman gain, L x T (zero for skipped samples).
%   eta: Running innovations power normalized by R, 1 x T (dimensionless; about 1 when the filter is
%       consistent; NaN for skipped samples).
%   a_kf_pred, P_kf_pred: predict_forward-step-ahead predicted coefficients and covariances,
%       L x T and L x L x T; column n is the prediction made after sample n - 1 (X0, P0 at
%       n = 1). With the random-walk model the predicted coefficients equal a_kf_prior and only
%       the covariance grows with predict_forward.
%   innovations: Innovations y(n) - y_prior(n), 1 x T (units of y; NaN for skipped samples).
%
% Notes:
%   - The coefficients follow MATLAB's AR convention (aryule, arburg): A(z) = 1 + a_1 z^-1 + ...
%     + a_L z^-L.
%   - An error is raised for an empty Q or innov_wlen, or for a Q, X0 or P0 of the wrong size.
%
% Example:
%   % Coefficient changes of about 0.01 per sample (Q = 0.01^2), defaults for R and gamma,
%   % a 0.5 s innovations window at the sampling frequency fs:
%   [~, ~, a_ks] = tvar_identify_kalman_adaptive(y, 2, 1e-4, [], [], round(0.5*fs));
%
% References:
%   H. E. Rauch, F. Tung and C. T. Striebel (1965). Maximum likelihood estimates of linear
%       dynamic systems. AIAA Journal, 3(8), 1445-1450, doi:10.2514/3.3166.
%   S. Haykin (2002). Adaptive Filter Theory, 4th ed., Prentice Hall.
%
% Revision History:
%   2008: First release
%   2023: Released as tvar_kalman_sys_identify, adapted from arma_kalman_filter (the TV-ARMA
%       Kalman filter renamed in 2023 from KalmanARFilter; now arma_filter_kalman) to identify
%       TV-AR coefficients. (The original line "Renamed from deprecated version KalmanARFilter()"
%       was inaccurate; corrected 2026-12-21.)
%   2026: The 8th argument (predict_forward) was read under nargin > 6 (a 7-argument call errored);
%       a scalar Q was added to every entry of the covariance (fully correlated random walks)
%       instead of Q * eye(L); the initial state was -y(1) (now zero coefficients); NaN samples
%       are skipped; help rewritten (it described arma_filter_kalman)
%   2026: Renamed from tvar_kalman_sys_identify (purpose-based names; tvar_kalman_sys_identify
%       remains as a deprecated wrapper), then from tvar_kalman_adaptive to
%       tvar_identify_kalman_adaptive, for coherence with the other
%       identification tools (no wrapper for tvar_kalman_adaptive)
%   2026: The innovations monitor window is a required input in samples (innov_wlen, 6th
%       argument; was the optional wlen, by default round(0.1 * T)); Q, R and gamma accept [].
%       The deprecated tvar_kalman_sys_identify keeps the legacy default.
%   2026: Optional initial values X0 and P0; the default P0 is a large multiple of the identity,
%       independent of Q (it was 1e8 * Q, so with Q = 0 the gain was zero and the coefficients
%       never moved); Q is required (its default var(y) carried the signal's units squared,
%       whereas the coefficients have no units)
%   2026: A warning when the given Q or R is zero; Q = 0 (recursive least squares) stays
%       supported and its zero-Q warning is expected.
%   2026: Python fixed to take a one-element array Q or P0 as a scalar, as
%       here; results unchanged here.
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%   2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2020-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Input arguments
signal_len = length(y);
y = y(:)';

if nargin < 6 || isempty(innov_wlen)
    error('tvar_identify_kalman_adaptive:innov_wlen', 'innov_wlen (the innovations monitoring window length, in samples) is required');
end
innov_monitor_win_len = innov_wlen;

if isempty(Q)
    error('tvar_identify_kalman_adaptive:Q', ['Q (the process noise covariance of the AR coefficients) is required: ' ...
        'the coefficients have no units, so choose it from their expected change per sample (Q = 0 for a constant AR model)']);
end

if all(Q(:) == 0)
    warning('tvar_identify_kalman_adaptive:zeroQ', 'tvar_identify_kalman_adaptive: Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0');
end
if ~isempty(R) && all(R(:) == 0)
    warning('tvar_identify_kalman_adaptive:zeroR', 'tvar_identify_kalman_adaptive: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
end

if isempty(R)
    R = var(y, 'omitnan');
end

if isempty(gamma)
    gamma = 1;
end

% varargin{1} (mode) is unused: there is a single model (random-walk AR coefficients)

if nargin > 7 && ~isempty(varargin{2})
    predict_forward = varargin{2};
else
    predict_forward = 1;
end

% Random-walk model of the coefficients
if isscalar(Q)
    Q = Q * eye(L); % independent random walks of the coefficients
elseif ~isequal(size(Q), [L, L])
    error('Q should be a scalar or an L x L matrix');
end
A = eye(L); % random-walk model of the coefficients

if nargin > 8 && ~isempty(varargin{3})
    X0 = varargin{3}(:);
    if numel(X0) ~= L
        error('tvar_identify_kalman_adaptive:X0', 'X0 should be a vector of length L');
    end
else
    X0 = zeros(L, 1);
end

if nargin > 9 && ~isempty(varargin{4})
    P0 = varargin{4};
else
    % |a_k| <= nchoosek(L, k) for a stable AR(L) polynomial: a prior standard deviation of 100
    % times the largest attainable coefficient is uninformative
    P0 = 1e4 * max(arrayfun(@(k) nchoosek(L, k), 1 : L))^2;
end
if isscalar(P0)
    P0 = P0 * eye(L);
elseif ~isequal(size(P0), [L, L])
    error('tvar_identify_kalman_adaptive:P0', 'P0 should be a scalar or an L x L matrix');
end

% Initial state, innovations power monitor (initialized at R) and storage
x_pred = X0;
x_prior = X0;
P_prior = P0;
P_pred = P0;

innovations_running_power = zeros(innov_monitor_win_len, 1) + R;
innovations = zeros(1, signal_len);

X_pred = zeros(L, signal_len);
P_kf_pred = zeros(L, L, signal_len);

X_post = zeros(L, signal_len);
P_kf_post = zeros(L, L, signal_len);

X_prior = zeros(L, signal_len);
P_kf_prior = zeros(L, L, signal_len);

kf_gain = zeros(L, signal_len);
eta = zeros(1, signal_len);

% Forward filtering stage
for n = 1 : signal_len
    % Regressor of the past L samples (zero-padded at the start)
    if n > L
        H = -y(n-1 : -1 : n-L);
    else
        H = [-y(n-1 : -1 : 1), zeros(1, L - n + 1)];
    end

    % Store results
    X_prior(:, n) = x_prior;
    P_kf_prior(:, :, n) = P_prior;

    X_pred(:, n) = x_pred;
    P_kf_pred(:, :, n) = P_pred;

    if ~isnan(y(n)) && all(~isnan(H)) % Measurement update (A posteriori updates)
        y_prior = H * x_prior;
        K = P_prior * H' / (H * P_prior * H' + R); % Kalman gain
        P_post = (eye(L) - K * H) * P_prior * (eye(L) - K * H)' + K * R * K'; % Stabilized Kalman cov. matrix
        innovations(n) = y(n) - y_prior;
        x_post = x_prior + K * innovations(n); % A posteriori state estimate

        % Running innovations power over the last innov_wlen samples; R
        % follows it with the adaptation factor gamma (nonstationary signals)
        innovations_running_power = [innovations(n) .^ 2; innovations_running_power(1:end - 1)];
        innovations_var = mean(innovations_running_power);
        eta(n) = innovations_var ./ R;
        R = gamma * R + (1 - gamma) * innovations_var;
    else % missing sample: no measurement update
        K = zeros(L, 1);
        P_post = P_prior;
        innovations(n) = nan;
        x_post = x_prior;
        eta(n) = nan;
    end

    % Store results
    X_post(:, n) = x_post;
    P_kf_post(:, :, n) = P_post;
    kf_gain(:, n) = K;

    % Time update (A priori updates)
    x_prior = A * x_post; % State update
    P_prior = A * P_post * A' + Q; % Cov. matrix update

    % predict_forward-step-ahead prediction
    x_pred = x_prior;
    P_pred = P_prior;
    for cntr = 1 : predict_forward - 1
        x_pred = A * x_pred; % State update
        P_pred = A * P_pred * A' + Q; % Cov. matrix update
    end
end

% Backward smoothing stage (Rauch-Tung-Striebel)
P_ks = zeros(size(P_kf_post));
P_ks(:, :, signal_len) = P_kf_post(:, :, signal_len);
X_smooth = zeros(size(X_post));
X_smooth(:, signal_len) = X_post(:, signal_len);
for n = signal_len - 1 : -1 : 1
    S = P_kf_post(:, :, n) * A' / P_kf_prior(:, :, n + 1);
    X_smooth(:, n) = X_post(:, n) + S * (X_smooth(:, n + 1) - X_prior(:, n + 1));
    P_ks(:, :, n) = P_kf_post(:, :, n) - S * (P_kf_prior(:, :, n + 1) - P_ks(:, :, n + 1)) * S';
end

a_kf_pred = X_pred; % Multi-step-ahead prediction results (pre-measurement)
a_kf_prior = X_prior; % One-step-ahead prediction results (pre-measurement)
a_kf_post = X_post; % Filtering results (post-measurement)
a_ks = X_smooth; % Smoothing results (forward-backward)
