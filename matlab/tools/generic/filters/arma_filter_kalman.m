function [y_kf_prior, y_kf_post, y_ks, P_kf_prior, P_kf_post, P_ks, kf_gain, eta, y_kf_pred, P_kf_pred, r] = arma_filter_kalman(y, b, a, q, r, gamma, innov_wlen, varargin)
% arma_filter_kalman - Kalman filter and smoother of a signal with an ARMA model observed in white noise.
%
%   The signal s(n) is modeled as the output of the rational filter
%   B(z)/A(z) driven by white noise w(n) of variance q, and is observed as
%   y(n) = s(n) + v(n), with white observation noise v(n) of variance r.
%   The transfer function is realized in state-space form (Kailath, 1980)
%
%       x(n+1) = A*x(n) + B*w(n),    y(n) = H*x(n) + v(n)
%
%   with L = length(a) - 1 states, in one of three realizations (mode):
%   'observer' (default) and 'controller' realize B(z)/A(z), and 'corrected'
%   realizes the autoregressive (AR) model 1/A(z) (b is ignored), observing
%   the one-step AR prediction H*x(n) = -a(2:end)'*[s(n-1); ...; s(n-L)].
%   A standard Kalman filter (Joseph-form covariance update) runs forward
%   over the samples and a Rauch-Tung-Striebel smoother runs backward over
%   the filter results. NaN samples (and samples with r = Inf) are missing:
%   the filter skips their measurement update and only predicts.
%
%   The innovations y(n) - H*x_prior(n) are monitored over a sliding window
%   of innov_wlen samples: their mean power, normalized by the nominal
%   innovation variance H*P_prior*H' + r, is the output eta, which stays
%   around 1 when the model and the noise variances fit the data. With
%   gamma < 1 the excess innovation power is also used to track a
%   nonstationary observation noise variance r (see gamma). The filter
%   applies to any signal with a known rational (e.g. AR fitted) spectrum,
%   such as denoising or predicting a biosignal with an AR model.
%
% Syntax:
%   [y_kf_prior, y_kf_post, y_ks, P_kf_prior, P_kf_post, P_ks, kf_gain, eta, y_kf_pred, P_kf_pred, r] = arma_filter_kalman(y, b, a, q, r, gamma, innov_wlen)
%   [...] = arma_filter_kalman(y, b, a, q, r, gamma, innov_wlen, mode, predict_forward)
%   [...] = arma_filter_kalman(y, b, a, q, r, gamma, innov_wlen, mode, predict_forward, X0, P0)
%   [...] = arma_filter_kalman(y, b, a, q, r, gamma, innov_wlen, mode, predict_forward, X0, P0, legacy)
%
% Inputs:
%   y: Noisy signal (vector, N samples; any amplitude unit); NaN samples are
%       treated as missing.
%   b: Numerator of the model transfer function (vector).
%   a: Denominator of the model transfer function (vector, length(b) <
%       length(a); the state dimension is L = length(a) - 1). Both are
%       normalized by a(1).
%   q: Variance of the driving noise w(n) of the model (units of y^2; [] for
%       the default
%       var(y), NaN samples omitted).
%   r: Observation noise variance (units of y^2), a scalar or a vector with one value per
%       sample (Inf: the sample is treated as missing); [] for the default
%       var(y), NaN samples omitted.
%   gamma: Forgetting factor of the adaptation of r, 0 <= gamma <= 1 ([] for
%       the default 1, no adaptation). With gamma ~= 1, after each sample n
%       r(n+1) = gamma*r(n) + (1 - gamma)*max(v(n) - H*P_prior(n)*H', 0),
%       where v(n) is the mean squared innovation over the last innov_wlen
%       samples and H*P_prior(n)*H' + r(n) its nominal variance: a recursive
%       exponential average with a time constant of about 1/(1 - gamma)
%       samples, started at the given scalar r. With a vector r, each given
%       value is blended with the innovation estimate instead:
%       r(n+1) = gamma*r_given(n+1) + (1 - gamma)*max(v(n) - H*P_prior(n)*H', 0)
%       (Inf entries, missing samples, stay Inf).
%   innov_wlen: Window length of the innovations monitoring and of the
%       adaptation of r (samples, required). A window longer than y is
%       capped at length(y) samples (the window is primed with the first
%       min(innov_wlen, length(y)) entries of r).
%   mode (optional): State-space realization: 'observer' (default) or
%       'controller' (realize B(z)/A(z), see Notes), or 'corrected' (an AR
%       model: realizes 1/A(z) - 1, the one-step prediction of the AR
%       process; b is ignored).
%   predict_forward (optional): Number of steps of the forward prediction
%       outputs y_kf_pred and P_kf_pred. Default 1 (one-step prediction).
%   X0 (optional): Initial state (L elements). Default ([]): the
%       minimum-norm state whose output is the median of y (NaN samples
%       omitted), H*X0 = median(y), i.e. pinv(H)*median(y):
%       [median(y); zeros(L - 1, 1)] in the 'observer' form, and
%       H'*median(y)/(H*H') in the 'controller' (H = b', b padded to L
%       taps) and 'corrected' (H = -a(2:end)') forms.
%   P0 (optional): Initial state covariance: a scalar (times the identity)
%       or an L x L matrix. Default ([]): 1e4*max(mean(y.^2), eps)*eye(L)
%       (NaN samples omitted) in the 'observer' and 'corrected' forms
%       (states in the units of y), and that divided by b'*b in the
%       'controller' form (states in the units of the input u of B(z),
%       s(n) = b'*[u(n-1); ...; u(n-L)], so that H*P0*H' is again 1e4 times
%       the power of y). This is a prior standard deviation 100 times the
%       RMS of y, uninformative relative to the signal (as in
%       smoothness_prior_filter_kalman). It does not depend on q, so with
%       q = 0 the filter still adapts and the smoother is not singular; eps
%       keeps it positive for an all-zero y.
%   legacy (optional): true to run the non-recursive adaptation of r of the
%       releases before 2026, r(n+1) = gamma*r_given(n+1) + (1 - gamma)*
%       max(v(n) - H*P_prior(n)*H', 0) for a scalar r as well, which keeps r
%       within a factor gamma of the given value. Default false. No effect
%       with gamma = 1.
%   A given q or r of zero (all entries) gives a warning (not an error):
%   with q = 0 the states evolve deterministically and the measurements
%   only correct the initial uncertainty P0 (the gain tends to zero, unless
%   the model is unstable); with r = 0 the measurements are taken as exact.
%
% Outputs:
%   y_kf_prior: One-step-ahead prediction of the Kalman filter, before the
%       measurement update (1 x N; units of y).
%   y_kf_post: Kalman filter estimate of the signal (1 x N; units of y).
%   y_ks: Kalman smoother estimate of the signal (1 x N; units of y).
%       The signal outputs (y_kf_prior, y_kf_post, y_ks, y_kf_pred) are the
%       estimates of the modeled signal s(n) in every mode: the observation
%       combination H*x(n) in the 'observer' (the first state) and
%       'controller' (b'*x(n), b padded to L taps) forms; in the 'corrected'
%       form, the AR process s(n) = x_1(n+1), estimated as H*x(n) (s(n) less
%       the driving noise w(n), which the samples up to n do not inform) and,
%       by the smoother, as the first component of the smoothed state at
%       n + 1.
%   P_kf_prior: A priori error covariance of the Kalman filter state (L x L x N).
%   P_kf_post: A posteriori error covariance of the Kalman filter state (L x L x N).
%   P_ks: Error covariance of the Kalman smoother state (L x L x N).
%       The covariances are in the squared units of the states, as P0 (units
%       of y^2 in the 'observer' and 'corrected' forms).
%   kf_gain: Kalman gains (L x N).
%   eta: Mean innovation power over the last innov_wlen samples normalized
%       by its nominal variance H*P_prior*H' + r (1 x N; dimensionless). Around 1 when the
%       filter is consistent with the data; persistently larger values
%       indicate a model mismatch or an underestimated r.
%   y_kf_pred: predict_forward-step-ahead prediction (1 x N; units of y; equal to
%       y_kf_prior for predict_forward = 1).
%   P_kf_pred: Error covariance of the predict_forward-step-ahead state
%       prediction (L x L x N).
%   r: Observation noise variances used (1 x N; units of y^2; adapted when
%       gamma ~= 1).
%
% Notes:
%   The ARMA model is assumed to be in the form s(z)/w(z) = B(z)/A(z), with
%   B(z) = b1 + b2*z^-1 + ... + bm*z^-(m-1) and
%   A(z) = a1 + a2*z^-1 + ... + an*z^-(n-1), m < n. The state-space model
%   realizes z^-(n-m) B(z)/A(z): the numerator is delayed to make the model
%   strictly proper (a pure delay of the white input, which does not change
%   the statistics of the modeled process).
%   The 'corrected' form observes the one-step AR prediction -a(2:end)'*x(n),
%   not the AR process itself: its model is y(n) = s(n) - w(n) + v(n), its
%   innovation variance leaves out q, so y_kf_post is not the minimum
%   mean-square estimate of s(n). It is kept for backward compatibility;
%   'controller' with b = 1 realizes the same AR process 1/A(z) with the
%   correct observation y(n) = s(n) + v(n).
%
% Example:
%   % Smooth a second-order AR process observed in white noise
%   % (defaults for q, r and gamma; a 0.5 s window at the sampling frequency fs).
%   [~, y_kf_post, y_ks] = arma_filter_kalman(y, 1, [1 -1.5 0.7], [], [], [], round(0.5*fs));
%
% References:
%   T. Kailath, Linear Systems, Prentice-Hall, 1980 (state-space
%   realizations, p. 50).
%   H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates
%   of linear dynamic systems," AIAA Journal, vol. 3, no. 8,
%   pp. 1445-1450, 1965, doi:10.2514/3.3166.
%
% Revision History:
%   2008: First release.
%   2023: Renamed from deprecated version KalmanARFilter().
%   2024: Updated help.
%   2026: Renamed from arma_kalman_filter (purpose-based names);
%       arma_kalman_filter remains as a deprecated wrapper. Numerators longer
%       than a scalar are padded to the state dimension (the padding assumed
%       a scalar b and errored otherwise); help corrected and completed.
%   2026: The innovations monitoring window is a required input in samples
%       (innov_wlen, 7th argument; was the optional wlen, by default
%       ceil(0.01*length(y))); q, r and gamma accept []. The deprecated
%       arma_kalman_filter and KalmanARFilter keep the legacy default.
%   2026: The signal outputs are the estimate of the modeled signal in every
%       realization (were the first state, one sample ahead or late outside
%       the observer form).
%   2026: Optional initial state X0 and covariance P0 (10th and 11th
%       inputs); a warning when the given q or r is zero. Default P0 =
%       1e4*max(mean(y.^2), eps)*eye(L) (divided by b'*b in the controller
%       form), independent of q (was diag([1e2*q, q, ...]), zero with
%       q = 0); default X0 = pinv(H)*median(y), whose output is median(y) in
%       every form (was [median(y); 0; ...]).
%   2026: The adaptation of a scalar r (gamma ~= 1) is recursive,
%       r(n+1) = gamma*r(n) + ...; it blended the given r(n+1). A vector r
%       keeps the per-sample blend. New input legacy (12th) runs the previous
%       adaptation. The deprecated arma_kalman_filter and KalmanARFilter pass
%       the legacy X0, P0 and legacy = true.
%   2026: The default q and r omit the NaN samples (var(y) was NaN for a
%       y with missing samples, so every output was NaN).
%   2026: An innov_wlen longer than y is capped at the length of y (MATLAB
%       stopped with an index error).
%   2026 (v5.1.1): Help and warning text of a zero q or r corrected: with q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


signal_len = length(y); % input signal length

% Input arguments (innov_wlen is required; the zero-noise warnings precede the defaults)
if nargin < 7 || isempty(innov_wlen)
    error('arma_filter_kalman:innov_wlen', 'innov_wlen (the innovations monitoring window length, in samples) is required');
end
innov_monitor_win_len = innov_wlen;

if ~isempty(q) && all(q(:) == 0)
    warning('arma_filter_kalman:zeroQ', 'arma_filter_kalman: q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give q > 0');
end
if ~isempty(r) && all(r(:) == 0)
    warning('arma_filter_kalman:zeroR', 'arma_filter_kalman: r (observation noise) is zero, so the measurements are taken as exact; give r > 0');
end

if isempty(q)
    q = var(y, 'omitnan'); % NaN samples are missing
end

if isempty(r)
    r = var(y, 'omitnan');
end

if isempty(gamma)
    gamma = 1;
end

if nargin > 7 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 'observer';
end

if nargin > 8 && ~isempty(varargin{2})
    predict_forward = varargin{2};
else
    predict_forward = 1;
end

if nargin > 11 && ~isempty(varargin{5})
    legacy = varargin{5};
    if ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
        error('arma_filter_kalman:legacy', 'legacy must be a logical scalar.');
    end
    legacy = logical(legacy);
else
    legacy = false;
end

if length(b) >= length(a)
    error('model is not strictly proper');
end

r_is_vector = ~isscalar(r); % a per-sample r is blended per sample when adapted (see gamma)
if isscalar(r)
    r = repmat(r, 1, signal_len);
else
    if length(r) ~= signal_len
        error('r should either be a scalar or a vector with the same length as the input signal');
    end

    if gamma ~= 1
        warning('r is a vector and gamma ~=1; r will be adapted over time.');
    end
end
r = r(:)';

% State-space model: coefficients normalized by a(1)
b = b / a(1);
a = a / a(1);

b = b(:);
a = a(:);
L = length(a) - 1;
b = [zeros(L - length(b), 1); b]; % numerator delayed to the state dimension (strictly proper model)

switch mode % Realizations: T. Kailath, Linear Systems, 1980, p. 50
    case 'corrected' % AR model 1/A(z); observes the one-step prediction -a(2:end)'*x(n)
        A = [-a(2:end)';...
            eye(L - 1), zeros(L - 1, 1)];
        B = [1; zeros(L - 1, 1)];
        H = -a(2:end)';
    case 'controller' % Controller form: states u(n-1), ..., u(n-L) with u = w/A(z)
        A = [-a(2:end)';...
            eye(L - 1), zeros(L - 1, 1)];
        B = [1; zeros(L - 1, 1)];
        H = b';
    case 'observer' % Observer form: the first state is the signal
        A = [-a(2:end), [eye(L - 1); zeros(1, L - 1)]];
        B = b;
        H = [1, zeros(1, L - 1)];
    otherwise
        error('Undefined mode');
end

if nargin > 9 && ~isempty(varargin{3})
    X0 = varargin{3}(:);
    if numel(X0) ~= L
        error('arma_filter_kalman:X0', 'X0 should be a vector of length L = length(a) - 1');
    end
else
    % Default X0: the minimum-norm state whose output is the median of y (NaN omitted),
    % H*X0 = median(y), i.e. pinv(H)*median(y): [median(y); 0; ...; 0] in the observer form
    % (H = [1 0 ... 0]), H'*median(y)/(H*H') in the controller (H = b') and corrected
    % (H = -a(2:end)') forms; zero if H is zero (corrected form of a = [1 0 ... 0]).
    hh = H*H';
    if hh > 0
        X0 = H'*(median(y, "omitnan")/hh);
    else
        X0 = zeros(L, 1);
    end
end
if nargin > 10 && ~isempty(varargin{4})
    P0 = varargin{4};
    if isscalar(P0)
        P0 = P0*eye(L);
    elseif ~isequal(size(P0), [L L])
        error('arma_filter_kalman:P0', 'P0 should be a scalar or an L x L matrix (L = length(a) - 1)');
    end
else
    % Default P0, uninformative relative to the signal and independent of q (with q = 0 the
    % filter still adapts to the data and the smoother is not singular): P0_FACTOR times the
    % power of y per state, in the units of the state, as in smoothness_prior_filter_kalman.
    % Observer form: every state is in the units of y. Corrected form: the states are past
    % samples of the AR process s (units of y). Controller form: the states are samples of u,
    % with s = b'*[u(n-1); ...; u(n-L)], so the power of u is about that of y divided by b'*b (the
    % white-noise gain of the numerator) and H*P0*H' = P0_FACTOR*power(y) as in the observer
    % form. eps keeps P0 positive definite for an all-zero y (or all-NaN y).
    P0_FACTOR = 1e4;
    pw = max(mean(y(:).^2, "omitnan"), eps);
    if strcmp(mode, 'controller')
        pw = pw/(b'*b);
    end
    P0 = P0_FACTOR*pw*eye(L);
end

x_pred = X0;
x_prior = X0;
P_prior = P0;
P_pred = P0;

% Innovation power window, primed with the given r (the nominal innovation level); a window
% longer than y is capped at its length
innovations_running_power = r(1 : min(innov_monitor_win_len, signal_len))';
% Running (recursively adapted) observation noise variance, from the first finite r (the Inf
% entries of r mark missing samples and are kept as they are)
r_adapted = r(find(isfinite(r), 1, 'first'));
if isempty(r_adapted)
    r_adapted = inf;
end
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
    % Store results
    X_prior(:, n) = x_prior;
    P_kf_prior(:, :, n) = P_prior;

    X_pred(:, n) = x_pred;
    P_kf_pred(:, :, n) = P_pred;

    % Measurement update (A posteriori updates)
    y_prior = H * x_prior;

    if ~isnan(y(n)) && ~isinf(r(n)) % normal update; missing samples (NaN y or Inf r) only predict
        innovations(n) = y(n) - y_prior;
        innovations_var_nominal = H * P_prior * H' + r(n);

        K = P_prior * H' / innovations_var_nominal; % Kalman gain

        x_post = x_prior + K * innovations(n); % A posteriori state estimate
        P_post = (eye(L) - K * H) * P_prior * (eye(L) - K * H)' + K * r(n) * K'; % Joseph form: stays symmetric positive semidefinite
    else
        innovations(n) = nan;
        innovations_var_nominal = inf;
        K = zeros(L, 1);
        x_post = x_prior;
        P_post = P_prior;
    end

    % Store results
    X_post(:, n) = x_post;
    P_kf_post(:, :, n) = P_post;
    kf_gain(:, n) = K;

    % Innovation monitoring: mean squared innovation over the last innov_wlen samples
    % versus its nominal variance (eta ~ 1 for a consistent filter); with gamma ~= 1 its
    % excess over the prior part H*P*H' tracks a nonstationary observation noise r
    innovations_running_power = [innovations(n) .^ 2; innovations_running_power(1:end - 1)];
    innovations_var_practical = mean(innovations_running_power, "omitnan");
    eta(n) = innovations_var_practical / innovations_var_nominal;
    if n < signal_len && gamma ~= 1
        if legacy || r_is_vector % per-sample blend of the given r(n+1) (vector r, or legacy)
            if isfinite(innovations_var_practical)
                r(n+1) = gamma * r(n+1) + (1 - gamma) * max(innovations_var_practical - H * P_prior * H', 0);
            end
        else % recursive: the previous adapted value; the innovation variance less its prior part H*P*H'
            if isfinite(innovations_var_practical)
                r_adapted = gamma * r_adapted + (1 - gamma) * max(innovations_var_practical - H * P_prior * H', 0);
            end
            if ~isinf(r(n+1)) % Inf: a missing sample, kept
                r(n+1) = r_adapted;
            end
        end
    end

    % Time update (A priori updates)
    x_prior = A * x_post; % State update
    P_prior = A * P_post * A' + B * q * B'; % Cov. matrix update

    % predict_forward-step prediction: propagate the prior without measurements
    x_pred = x_prior;
    P_pred = P_prior;
    if predict_forward > 1
        for cntr = 1 : predict_forward - 1
            x_pred = A * x_pred; % State update
            P_pred = A * P_pred * A' + B * q * B'; % Cov. matrix update
        end
    end

end

% Backward smoothing stage (Rauch-Tung-Striebel)
P_ks = zeros(size(P_kf_post));
P_ks(:, :, signal_len) = P_kf_post(:, :, signal_len);
X_smooth = zeros(size(X_post));
X_smooth(:, signal_len) = X_post(:, signal_len);
for n = signal_len - 1 : -1 : 1
    S = P_kf_post(:, :, n) * A' / P_kf_prior(:, :, n + 1); % smoother gain
    X_smooth(:, n) = X_post(:, n) + S * (X_smooth(:, n + 1) - X_prior(:, n + 1));
    P_ks(:, :, n) = P_kf_post(:, :, n) - S * (P_kf_prior(:, :, n + 1) - P_ks(:, :, n + 1)) * S';
end

% Outputs: the estimate of the modeled signal s(n), which is the first state only in the
% observer form:
% - 'observer': s(n) = H*x(n) = x_1(n), the first state.
% - 'controller': x(n) = [u(n-1); ...; u(n-L)] with u = w/A(z) (x_1(n+1) = -a(2:end)'*x(n) +
%   w(n)), and s(n) = H*x(n) = sum_i b_i*u(n-i) (b padded to L taps): the observation
%   combination, not the first state (u(n-1), which is s(n + L - 1) for b = 1).
% - 'corrected': same A and x(n) as 'controller'; the AR process is s(n) = x_1(n+1) =
%   -a(2:end)'*x(n) + w(n) (A(z)s(n) = w(n)), while H*x(n) = s(n) - w(n) is its one-step
%   prediction from s(n-1), ..., s(n-L) (the observation model 1/A(z) - 1). Since w(n) is
%   independent of the samples up to n, the estimate of s(n) from them is H*x(n) (H = the
%   first row of A; prior, filter and prediction outputs); the smoother output is the first
%   component of the next smoothed state, x_1(n+1) (H*x(N) at the last sample).
y_kf_pred = H * X_pred; % Multi-step-ahead prediction results (pre-measurement)
y_kf_prior = H * X_prior; % One-step-ahead prediction results (pre-measurement)
y_kf_post = H * X_post; % Filtering results (post-measurement)
if strcmp(mode, 'corrected')
    y_ks = [X_smooth(1, 2 : end), H * X_smooth(:, end)]; % Smoothing results (forward-backward)
else
    y_ks = H * X_smooth; % Smoothing results (forward-backward)
end
