function [y1, y2, Pbar, Phat, PSmoothed, Kgain, innovations, alpha] = tf_filter_kalman(x, b, a, Q, R, gamma, innov_wlen, varargin)
% tf_filter_kalman - Kalman filter and smoother of a signal modeled as the output of a transfer function driven by white noise.
%
%   The signal s(n) is modeled as the output of the strictly proper
%   transfer function b(z)/a(z) driven by white noise of variance Q, and
%   is observed in white noise of variance R, x(n) = s(n) + v(n). The
%   model is put in state-space form with L = length(a) - 1 states, in the
%   observer or the controller canonical form (Kailath, 1980):
%
%       state(n+1) = A*state(n) + B*w(n),    x(n) = H*state(n) + v(n)
%
%   A Kalman filter (Joseph-form covariance update) runs forward and a
%   Rauch-Tung-Striebel smoother backward; the outputs are the estimates
%   H*state(n) of s(n). For nonstationary noise, R can track the innovations
%   (gamma < 1), as in ecg_den_ekf_smoother, and the whiteness of the
%   innovations is monitored by alpha. Typical uses are the denoising of a
%   biosignal (e.g. EEG) whose spectrum is described by an AR or ARMA model.
%
% Syntax:
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain, innovations, alpha] = tf_filter_kalman(x, b, a, Q, R, gamma, innov_wlen)
%   [...] = tf_filter_kalman(x, b, a, Q, R, gamma, innov_wlen, mode)
%   [...] = tf_filter_kalman(x, b, a, Q, R, gamma, innov_wlen, mode, X0, P0)
%
% Inputs:
%   x: Noisy signal (vector, N samples; any amplitude unit).
%   b, a: Numerator and denominator of the model transfer function
%       (length(b) < length(a)); both are normalized by a(1).
%   Q: Variance of the driving noise (units of x^2; [] for the default var(x)).
%   R: Observation noise variance (units of x^2), a scalar or a vector with one
%       value per sample ([] for the default var(x)).
%   gamma: Forgetting factor of the observation noise variance,
%       0 < gamma <= 1 (1: fixed R). With gamma < 1, R (then a scalar) is
%       updated after each sample as gamma*R + (1 - gamma)*(mean squared
%       innovation over the last innov_wlen samples). [] for the default 1.
%       The adapted R is the average of the squared innovations, whose
%       expected value is H*P*H' + R (the prior part included), so it is
%       biased upward by H*P*H' (arma_filter_kalman subtracts it).
%   innov_wlen: Window length (samples; required) of the innovation
%       whiteness monitor alpha and of the R adaptation.
%   mode (optional): State-space form, 'obsvr' (observer, default) or
%       'contr' (controller); any other value selects the observer form.
%   X0 (optional): Initial state (L elements, L = length(a) - 1). Default
%       ([]): the minimum-norm state whose output is the first sample,
%       H*X0 = x(1), i.e. pinv(H)*x(1): [x(1); zeros(L - 1, 1)] in the
%       observer form and b*x(1)/(b'*b) (b padded to L taps) in the
%       controller form.
%   P0 (optional): Initial state covariance: a scalar (times the identity)
%       or an L x L matrix. Default ([]): 1e4*max(mean(x.^2), eps)*eye(L)
%       in the observer form (states in the units of x) and that divided
%       by b'*b in the controller form (states in the units of the input
%       u of b(z), s = b'*[u(n-1); ...]), so that H*P0*H' is 1e4 times the
%       power of x in both forms: a prior standard deviation of the output
%       100 times the RMS of x, uninformative relative to the signal (as
%       in smoothness_prior_filter_kalman). It does not depend on Q, so
%       with Q = 0 the filter still adapts and the smoother is not
%       singular; eps keeps it positive for an all-zero x.
%   A given Q or R of zero (all entries) gives a warning (not an error):
%   with Q = 0 the states evolve deterministically and the measurements
%   only correct the initial uncertainty P0 (the gain tends to zero, unless
%   the model is unstable); with R = 0 the measurements are taken as exact.
%
% Outputs:
%   y1: Kalman filter output: the estimate of the modeled signal s(n) (the
%       output of the transfer function) from the samples up to n (1 x N; units
%       of x).
%   y2: Kalman smoother output: the estimate of s(n) from all the samples
%       (1 x N; units of x). In both forms s(n) = H*state(n), the state combination of
%       the observation model: the first state in the observer form, and
%       b'*state(n) (b padded to L taps) in the controller form.
%   Pbar, Phat, PSmoothed: A priori, filter and smoother state covariance
%       matrices (L x L x N, L = length(a) - 1), in the squared units of the
%       states, as P0 (units of x^2 in the observer form).
%   Kgain: Kalman gains (L x N).
%   innovations: Innovation signal x(n) - H*state_prior(n) (1 x N; units of x).
%   alpha: Innovation whiteness monitor: the squared innovation normalized
%       by its predicted variance, averaged over the last innov_wlen samples
%       (1 x N; dimensionless, close to 1 when the model and R fit the data).
%
% Notes:
%   NaN samples are not supported (they propagate to all outputs);
%   arma_filter_kalman treats them as missing.
%
% Example:
%   % Smooth an AR(2) process in white noise (defaults for Q, R and gamma;
%   % a 0.5 s window at the sampling frequency fs)
%   [~, y2] = tf_filter_kalman(x, 1, [1 -1.6 0.8], [], [], [], round(0.5*fs));
%
% References:
%   T. Kailath, Linear Systems, Prentice-Hall, 1980 (canonical
%   state-space realizations).
%   H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates
%   of linear dynamic systems," AIAA Journal, vol. 3, no. 8,
%   pp. 1445-1450, 1965, doi:10.2514/3.3166.
%
% Revision History:
%   2008: First release.
%   2026: Renamed from KalmanSmoother (snake_case); KalmanSmoother remains
%       as a deprecated wrapper and passes the legacy defaults. A scalar R
%       is used for every sample (it was indexed per sample, so a scalar R
%       stopped the function at the second sample).
%   2026: gamma and the window implemented (they were unused; the R
%       adaptation was commented out in the original): R adaptation and the
%       innovation whiteness monitor (new output alpha) of
%       ecg_den_ekf_smoother. Numerators longer than a scalar are padded to
%       the state dimension (the padding assumed a scalar b).
%   2026: The window of the innovation monitor and R adaptation is a
%       required input in samples (innov_wlen, 7th argument; was the optional
%       VarWinlen, by default max(1, round(length(x)/10))); Q, R and gamma
%       accept [].
%   2026: The outputs are the estimate of the modeled signal in every
%       realization (were the first state, one sample ahead or late in the
%       controller form).
%   2026: Optional initial state X0 and covariance P0 (9th and 10th
%       inputs); a warning when the given Q or R is zero. Default P0 =
%       1e4*max(mean(x.^2), eps)*eye(L)/(H*H'), independent of Q (was
%       2*Q*diag([1, 0.01, ...]), zero with Q = 0); default X0 =
%       pinv(H)*x(1), whose output is x(1) in the controller form too (was
%       [x(1); 0; ...]).
%   2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Input arguments (innov_wlen is required; the zero-noise warnings precede the defaults)
if nargin < 7 || isempty(innov_wlen)
    error('tf_filter_kalman:innov_wlen', 'innov_wlen (the innovation monitoring window length, in samples) is required');
end
VarWinlen = innov_wlen;
if ~isempty(Q) && all(Q(:) == 0)
    warning('tf_filter_kalman:zeroQ', 'tf_filter_kalman: Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0');
end
if ~isempty(R) && all(R(:) == 0)
    warning('tf_filter_kalman:zeroR', 'tf_filter_kalman: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
end
if isempty(Q)
    Q = var(x);
end
if isempty(R)
    R = var(x);
end
if isempty(gamma)
    gamma = 1;
end
if nargin > 7 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 'obsvr';
end
if gamma < 1 && ~isscalar(R)
    error('R must be a scalar when it adapts (gamma < 1)');
end
if isscalar(R)
    R = R * ones(1, length(x)); % one value per sample (adapted in place when gamma < 1)
end
if length(b) >= length(a)
    error('model is not strictly proper');
end

% State-space model: coefficients normalized by a(1)
b = b/a(1);
a = a/a(1);
b = b(:);
a = a(:);
L = length(a) - 1;
b = [zeros(L - length(b), 1); b]; % numerator delayed to the state dimension (strictly proper model)
if strcmp(mode, 'contr') % controller form: states u(n-1), ..., u(n-L) with u = w/a(z)
    A = [-a(2 : end)'; eye(L - 1) zeros(L - 1, 1)];
    B = [1 ; zeros(L - 1, 1)];
    H = b';
else                     % observer form: the first state is the signal
    A = [-a(2 : end) [eye(L - 1); zeros(1, L - 1)]];
    B = b;
    H = [1 zeros(1, L - 1)];
end

if nargin > 8 && ~isempty(varargin{2})
    X0 = varargin{2}(:);
    if numel(X0) ~= L
        error('tf_filter_kalman:X0', 'X0 should be a vector of length L = length(a) - 1');
    end
else
    % Default X0: the minimum-norm state that reproduces the first sample, H*X0 = x(1), i.e.
    % pinv(H)*x(1). Observer form: [x(1); 0; ...; 0] (H = [1 0 ... 0]). Controller form: the
    % state [u(n-1); ...; u(n-L)] with s(n) = b'*x(n), so X0 = b*x(1)/(b'*b) (the steady state
    % of a constant input, x(1)/sum(b)*ones(L, 1), is undefined when sum(b) = 0).
    X0 = H'*(x(1)/(H*H'));
end
if nargin > 9 && ~isempty(varargin{3})
    P0 = varargin{3};
    if isscalar(P0)
        P0 = P0*eye(L);
    elseif ~isequal(size(P0), [L L])
        error('tf_filter_kalman:P0', 'P0 should be a scalar or an L x L matrix (L = length(a) - 1)');
    end
else
    % Default P0, uninformative relative to the signal and independent of Q (with Q = 0 the
    % filter still adapts to the data and the smoother is not singular): P0_FACTOR times the
    % power of x per state, in the units of the state, as in smoothness_prior_filter_kalman.
    % Observer form: every state is in the units of x (x_1 = s, the others are sums of
    % a-weighted samples of s and b-weighted inputs). Controller form: the states are samples of
    % u, with s = b'*[u(n-1); ...; u(n-L)], so the power of u is about that of x divided by b'*b
    % (the white-noise gain of the numerator), which gives H*P0*H' = P0_FACTOR*power(x) as in the
    % observer form. eps keeps P0 positive definite for an all-zero x.
    P0_FACTOR = 1e4;
    P0 = P0_FACTOR*max(mean(x(:).^2), eps)/(H*H')*eye(L);
end
Xminus = X0;
Pminus = P0;
Samples = length(x);
Xhat = zeros(L, Samples);
innovations = zeros(1, Samples);
Phat = zeros(L, L, Samples);
Xbar = zeros(L, Samples);
Pbar = zeros(L, L, Samples);
Kgain = zeros(L, Samples);
alpha = zeros(1, Samples);
mem1 = ones(1, VarWinlen);           % normalized squared innovations (whiteness monitor)
mem2 = zeros(1, VarWinlen) + R(1);   % squared innovations (R adaptation)

% Forward Kalman filtering
for k = 1 : Samples
    Xbar(:, k) = Xminus;
    Pbar(:, :, k) = Pminus;
    Yminus = H*Xminus;
    M = H*Pminus*H' + R(k);          % predicted innovation variance
    K = Pminus*H'/M;
    Pplus = (eye(L) - K*H)*Pminus*(eye(L) - K*H)' + K*R(k)*K'; % Joseph form
    innovations(k) = x(k) - Yminus;
    % Whiteness monitor: mean normalized squared innovation over the window (about 1 if consistent)
    mem1 = [innovations(k)^2/M, mem1(1 : end - 1)];
    alpha(k) = mean(mem1);
    if gamma < 1 && k < Samples      % R for the next sample: exponential average of the mean squared innovation
        mem2 = [innovations(k)^2, mem2(1 : end - 1)];
        R(k + 1) = gamma*R(k) + (1 - gamma)*mean(mem2);
    end
    Xplus = Xminus + K*innovations(k);
    Xminus = A*Xplus;
    Pminus = A*Pplus*A' + B*Q*B';
    Xhat(:, k) = Xplus;
    Phat(:, :, k) = Pplus;
    Kgain(:, k) = K;
end

% Backward Rauch-Tung-Striebel smoothing
PSmoothed = zeros(size(Phat));
X = zeros(size(Xhat));
PSmoothed(:, :, Samples) = Phat(:, :, Samples);
X(:, Samples) = Xhat(:, Samples);
for k = Samples - 1 : -1 : 1
    S = Phat(:, :, k) * A' / Pbar(:, :, k + 1); % smoother gain
    X(:, k) = Xhat(:, k) + S * (X(:, k + 1) - Xbar(:, k + 1));
    PSmoothed(:, :, k) = Phat(:, :, k) - S * (Pbar(:, :, k + 1) - PSmoothed(:, :, k + 1)) * S';
end

% Outputs: the modeled signal s(n) = H*state(n) of the observation model x(n) = H*state(n) + v(n).
% Observer form: H = [1 0 ... 0], s(n) is the first state. Controller form: the state is
% [u(n-1); ...; u(n-L)] with u = w/a(z), so the first state is u(n-1), and s(n) = H*state(n) =
% sum_i b_i*u(n-i) (b padded to L taps) combines all the states; for b = 1 (padded [0 ... 0 1])
% s(n) = u(n-L), the last state, while the first state is s(n + L - 1).
y1 = H*Xhat;
y2 = H*X;
end
