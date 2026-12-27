function [y1, y2, Pbar, Phat, PSmoothed, Kgain, alpha, y3, PPhat, KKgain, margin] = smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, X0, P0, y3_mode, defaults, theta_rel)
% smoothness_prior_filter_kalman - Kalman filter, Kalman smoother and H-infinity filter of a signal
%   with a smoothness prior (a random walk of order 'order').
%
%   The signal is modeled as the output of 1/(1 - z^-1)^order driven by white
%   noise of variance Q (a smoothness prior: its order-th finite difference is
%   white; order 1 is a random walk, order 2 a random walk of the slope),
%   observed in white noise of variance R. The model is written in observer
%   canonical form (state of dimension order, observation H = [1 0 ... 0],
%   process noise on the last state component) and tracked by a Kalman filter
%   (y1), a Rauch-Tung-Striebel smoother (y2) and an H-infinity filter (y3).
%   The ratio Q/R sets the smoothness: a small Q/R gives a smoother output
%   that follows fast changes of the signal less closely; the default
%   Q = 1e-4*R fixes the ratio, so the filter does not depend on the units
%   of x when R is given in them (R scales with x^2). Two optional
%   adaptations follow nonstationary signals such as the ECG:
%     - R (gamma < 1): at each sample R <- gamma*R + (1 - gamma)*m, with m the
%       mean squared innovation over the last q_adapt_wlen samples;
%     - Q (Qadapt): Q = Q0 * (local power / global power), the power of the
%       last q_adapt_wlen + 1 samples relative to the whole record, so the
%       prior is looser (Q larger) where the signal is strong (e.g. on the
%       QRS complexes) and tighter where it is weak; Q0 is the given Q.
%   alpha monitors the whiteness of the innovations: the squared innovation
%   divided by its predicted variance (H*Pbar*H' + R), averaged over the last
%   q_adapt_wlen samples; it stays near 1 when the model and the noise
%   variances fit the data.
%
% Syntax:
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain, alpha, y3, PPhat, KKgain, margin] = smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, X0, P0, y3_mode)
%   [...] = smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, X0, P0, y3_mode, defaults)
%   [...] = smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, X0, P0, y3_mode, defaults, theta_rel)
%
% Inputs:
%   x: Noisy signal (vector, any orientation; any units).
%   R: Initial observation noise variance (units of x^2).
%   order: Order of the smoothness prior ([] for the default 2). Any order
%       is smoothed with the default (full-rank) P0. With a P0 of rank
%       below order - 1, the a priori covariance of the first samples is
%       singular and the Kalman smoother cannot invert it: only the filters
%       are computed (with a warning) and y2 and PSmoothed are NaN.
%   Q: Variance of the driving noise (units of x^2). [] for the default
%       1e-4*R (relative to the given R, computed as R/1e4: Q/R = 1e-4, the
%       ratio of the help example, R = 0.01 with the former default 1e-6);
%       with defaults = 'legacy', 1e-6 (an absolute value: the ratio Q/R
%       then depends on the units of x through R).
%   gamma: Adaptation rate of R, 0 < gamma <= 1 (1: fixed R; [] for the
%       default 0.9).
%       The adapted R is the average of the squared innovations, whose
%       expected value is H*P*H' + R (the prior part included), so it is
%       biased upward by H*P*H' (arma_filter_kalman subtracts it).
%       The H-infinity pass (y3) starts from the R left at the end of the
%       Kalman pass (and its innovations window) and keeps adapting it
%       with the innovations of the Kalman pass; Q is recomputed from the
%       data at each sample before use when Qadapt is true (the given Q
%       otherwise), so the Q left by the Kalman pass has no effect.
%   Qadapt: Adapt Q to the power of the last q_adapt_wlen + 1 samples
%       (true/false; [] for the default true).
%   q_adapt_wlen: Window length (samples; required) of the adaptation of Q
%       and R and of the innovation whiteness monitor alpha.
%   X0: Initial state (order elements; [] or omitted for the default
%       x(1)*cumsum(a(1:order)), the state of a constant signal equal to
%       x(1) in the observer form, where a = [1, a(2), ..., a(order+1)] are
%       the coefficients of (1 - z^-1)^order). Also the initial state of the
%       H-infinity filter.
%   P0: Initial state covariance: a scalar (times the identity), an
%       order x order matrix, or an order x order x 2 array whose second
%       page is the initial matrix of the H-infinity filter (otherwise it
%       starts from P0 too). [] or omitted for the default
%       1e4*max(mean(x.^2), eps)*eye(order): a diagonal, full-rank
%       covariance whose standard deviation is 100 times the RMS of the
%       signal, so the prior is uninformative relative to the signal (the
%       common practice of starting a Kalman filter from a very large P0).
%       It is scaled by the signal power so that it has the units of x^2;
%       eps keeps it full rank for an all-zero signal.
%   y3_mode: Output y3 of the H-infinity filter ([] or omitted for the
%       default 'a-posteriori'):
%       'a-posteriori': y3(k) = H*x(k|k), the estimate of the signal at
%           sample k from x(1..k), aligned with x, y1 and y2;
%       'one-step-prediction': y3(k) = H*x(k+1|k) = H*A*x(k|k), the
%           prediction of the signal at sample k + 1 (the legacy output,
%           one sample ahead of x).
%   defaults: Defaults of Q and of the H-infinity bound when they are not
%       given ([] or omitted for 'scale-invariant'): 'scale-invariant',
%       Q = 1e-4*R (the initial R given) and theta = 0.01/R (theta_rel);
%       'legacy', Q = 1e-6 and theta = 1, the former absolute values (in
%       units of x^2 and 1/x^2, so the result depends on the units of x;
%       no existence check). A given Q or theta_rel is used as given with
%       either value.
%   theta_rel: Performance bound of the H-infinity filter relative to the
%       observation noise (dimensionless; [] or omitted for the default
%       0.01): theta = theta_rel/R at each sample, with R the current
%       (possibly adapted) observation variance. 0 gives the Kalman
%       filter; a larger value gives a more conservative (worst-case)
%       filter with a larger gain. With 0 <= theta_rel < 1 the filter
%       always exists; see Notes for theta_rel >= 1.
%   A given Q or R of zero gives a warning (not an error): with Q = 0 the
%   states evolve deterministically and the measurements only correct the
%   initial uncertainty P0 (the gain tends to zero, unless the model is
%   unstable); with R = 0 the measurements are taken as exact. The adapted
%   Q and R may become zero internally without a warning. Q is not adapted
%   for an all-zero record (its global power is zero): Q stays at the given
%   value and the outputs are zeros.
%
% Outputs:
%   y1: Kalman filter output (causal), 1 x N (units of x).
%   y2: Kalman smoother output (non-causal), 1 x N (units of x).
%   Pbar, Phat, PSmoothed: A priori, filter and smoother state covariance
%       matrices (order x order x N; units of x^2).
%   Kgain: Kalman gains (order x N; dimensionless).
%   alpha: Normalized innovation power (whiteness monitor), averaged over the
%       last q_adapt_wlen samples (1 x N; dimensionless).
%   y3: H-infinity filter output, 1 x N (units of x): the a posteriori
%       estimate H*x(k|k) by default, the one-step prediction H*x(k+1|k)
%       with y3_mode = 'one-step-prediction' (see Notes).
%   PPhat: H-infinity filter matrices (order x order x N).
%   KKgain: H-infinity filter gains (order x N).
%   margin: Reserved (zeros, order x N).
%
% Notes:
%   - H-infinity filter: the recursion of Simon (2006) with L = H, S = 1 and
%       theta = theta_rel/R: M = I - theta*L'*S*L*P + H'*H*P/R, K = P*M^-1*H'/R,
%       x(k|k) = x(k|k-1) + K*(x(k) - H*x(k|k-1)), x(k+1|k) = A*x(k|k),
%       P <- A*P*M^-1*A' + B*Q*B'. The recursion propagates the prediction
%       x(k+1|k); x(k|k) is the a posteriori estimate it is propagated
%       from (with the same gain K), so y3 = H*x(k|k) is aligned with x.
%       (The worst-case bound of Simon (2006) is derived for the
%       prediction; x(k|k) is its measurement update with the same gain.)
%       In a check (3 and 7 Hz sines in white noise, fs = 200 Hz, order 2,
%       fixed Q and R) the prediction was 0.98 and 0.89 sample ahead of the
%       a posteriori estimate at 3 and 7 Hz, whose phase delay matched that
%       of y1 to 0.03 sample. It bounds the worst-case estimation
%       error instead of minimizing its variance, so it is less sensitive
%       to model mismatch than the Kalman filter.
%   - H-infinity bound: theta multiplies L'*S*L*P, with P in units of
%       x^2, so theta has the units of 1/x^2. It is set relative to the
%       observation noise, theta = theta_rel/R, so that y3 does not depend
%       on the units of x when R is given in them: y3(c*x, c^2*R) =
%       c*y3(x, R). The default 0.01 is theta = 1 at R = 0.01, the former
%       fixed value at the R of the help example. The filter exists at a
%       sample when P^-1 - theta*L'*S*L + H'*H/R is positive definite;
%       with L = H and S = 1 this is 1 + (1/R - theta)*H*P*H' > 0 (the
%       determinant of M), which holds for any theta_rel < 1 and gives
%       the gain K(1) = p/(R + (1 - theta_rel)*p), p = H*P*H' (at most
%       1/(1 - theta_rel); a theta_rel above 0.5 allows a gain above 2,
%       with which the estimate oscillates and can diverge although the
%       filter exists). At a sample
%       where the condition fails (possible with theta_rel >= 1) the
%       Kalman update (theta = 0) is used for that sample, and one
%       warning (smoothness_prior_filter_kalman:hinfExistence) gives the
%       number of such samples and the first one. With defaults = 'legacy'
%       theta = 1 is absolute and unchecked: y3 then diverges for records
%       whose R is not much smaller than 1 (e.g. an ECG in uV).
%   - For a stable filter the effect of X0 and P0 vanishes over time, so a
%       large P0 mainly lets the first samples set the state. The factor 1e4
%       is not critical: in a test (sine plus white noise, orders 2-3) the
%       RMS errors of the Kalman filter and smoother agreed to 2-3 digits
%       for factors 1e2 to 1e10, and the Kalman filter of the first 12
%       samples (Joseph-form covariance update) matched an exact rational
%       computation to 2e-14 for factors up to 1e12, so a large P0 causes no
%       cancellation. The H-infinity filter at order 4 can still diverge
%       (10 of 80 test runs; 42 of 80 with the legacy start [x(1); 0],
%       100*B*Q*B'), independently of the factor.
%   - Default Q: on a PTB sample ECG (leads I-III, 25 s, 1 kHz, mV, white
%       noise of std 0.05 mV added, R = 0.01, 0.5 s window) the smoother
%       error against the clean lead was 21, 41, 38 % with Q = 1e-4*R (the
%       same as the legacy Q = 1e-6 at this R) and 57, 71, 68 % with
%       Q = 1e-6*var(x) (noisy input: 42, 20, 29 %). With the same leads in
%       uV (x times 1e3, R times 1e6) Q = 1e-4*R gives the same errors and
%       the legacy Q = 1e-6 84-99 %. Q relative to R keeps
%       the ratio when x and R change units; 1e-6*var(x) would not, since R
%       is a given input.
%
% Example:
%   % ECG denoising (fs in Hz) with the default order, Q, gamma and Qadapt
%   % and a 0.5 s adaptation window
%   [~, y2] = smoothness_prior_filter_kalman(ecg, 0.01, [], [], [], [], round(0.5*fs));
%
% References:
%   R. Sameni, Online filtering using piecewise smoothness priors: Application
%   to normal and abnormal electrocardiogram denoising, Signal Processing,
%   Volume 133, 2017, Pages 52-63, doi:10.1016/j.sigpro.2016.10.019.
%   D. Simon, Optimal State Estimation: Kalman, H Infinity, and Nonlinear
%   Approaches. Hoboken, NJ: Wiley, 2006.
%
% Revision History:
%   2015: First release
%   2026: Renamed from KalmanSmoothingPriorsFilter (snake_case; briefly
%       kalman_smoothness_priors_filter); KalmanSmoothingPriorsFilter remains
%       as a deprecated wrapper that passes the legacy settings. The
%       settings that were fixed in the code (order 2, Q = 2e-8*fs with
%       fs = 1000, gamma = 0.9, Q adaptation, windows of 100 samples) are
%       inputs; default Q 1e-6 (was 2e-5). Shares its Kalman filter and
%       smoother with ecg_den_smoothness_priors_kf.
%   2026: The adaptation window is a required input in samples
%       (q_adapt_wlen, 7th argument; was the optional wlen, by default 100);
%       order, Q, gamma and Qadapt accept [].
%   2026: Optional initial state X0 and covariance P0 (8th and 9th inputs,
%       also the start of the H-infinity filter). Default X0: the state of
%       a constant signal equal to x(1) (was [x(1); 0], a ramp of slope
%       x(1) per sample); default P0: 1e4*max(mean(x.^2), eps)*eye(order)
%       (was 100*B*Q*B', rank 1). This removes the start-up error and the
%       divergence of an offset signal, the NaN of a signal that starts
%       with exact zeros, and the order > 2 limit of the smoother (the
%       smoother is skipped with a warning only for a user P0 of rank below
%       order - 1).
%   2026: A warning when the given Q or R is zero.
%   2026: Help: the adapted R is biased upward by H*P*H'; the H-infinity
%       pass starts from the R left by the Kalman pass (no code change).
%   2026: y3 is the a posteriori H-infinity estimate H*x(k|k), aligned with
%       x (was the one-step prediction H*x(k+1|k), one sample ahead);
%       optional y3_mode (10th input), 'one-step-prediction' for the legacy
%       output. KalmanSmoothingPriorsFilter keeps the legacy output.
%   2026: Default Q = 1e-4*R, relative to the given R (was 1e-6, an
%       absolute value, so the ratio Q/R depended on the units of x; equal
%       for R = 0.01); optional defaults (11th input), 'legacy' for the
%       former default.
%   2026 (v5.1.0): The H-infinity bound is relative to the observation
%       noise, theta = theta_rel/R (optional theta_rel, 12th input, default
%       0.01; was the absolute theta = 1, so y3 depended on the units of x
%       and diverged for R not much smaller than 1), with a check of the
%       existence condition (Kalman update and one warning where it
%       fails); defaults = 'legacy' keeps theta = 1. Q is not adapted for
%       an all-zero record (the outputs were NaN).
%   2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 7 || isempty(q_adapt_wlen)
    error('smoothness_prior_filter_kalman:q_adapt_wlen', 'q_adapt_wlen (the adaptation window length, in samples) is required');
end
wlen = q_adapt_wlen;
if ~isempty(Q) && all(Q(:) == 0)
    warning('smoothness_prior_filter_kalman:zeroQ', 'smoothness_prior_filter_kalman: Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0');
end
if ~isempty(R) && all(R(:) == 0)
    warning('smoothness_prior_filter_kalman:zeroR', 'smoothness_prior_filter_kalman: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
end
if isempty(order), order = 2; end
if nargin < 11 || isempty(defaults), defaults = 'scale-invariant'; end
is_text = ischar(defaults) || (isstring(defaults) && isscalar(defaults));
if ~(is_text && any(strcmpi(defaults, {'scale-invariant', 'legacy'})))
    error('smoothness_prior_filter_kalman:defaults', 'defaults must be ''scale-invariant'' or ''legacy''');
end
if isempty(Q)
    if strcmpi(defaults, 'legacy')
        Q = 1e-6; % legacy default (absolute, units of x^2)
    else
        % Q relative to the given R: Q/R = 1e-4, the ratio of the help example (R = 0.01, former
        % Q = 1e-6). R/1e4 (not 1e-4*R) gives exactly 1e-6 for R = 0.01.
        Q_R_RATIO_INV = 1e4;
        Q = R/Q_R_RATIO_INV;
    end
end
if isempty(gamma), gamma = 0.9; end
if isempty(Qadapt), Qadapt = true; end
if nargin < 8, X0 = []; end
if nargin < 9, P0 = []; end
if nargin < 10 || isempty(y3_mode), y3_mode = 'a-posteriori'; end
if nargin < 12, theta_rel = []; end
% H-infinity bound: relative to the current R by default; the legacy bound is the absolute theta = 1
theta_legacy = isempty(theta_rel) && strcmpi(defaults, 'legacy');
if isempty(theta_rel)
    theta_rel = 0.01; % theta = 1 at R = 0.01 (the former fixed bound at the R of the help example)
elseif ~(isnumeric(theta_rel) && isscalar(theta_rel) && isreal(theta_rel) && theta_rel >= 0)
    error('smoothness_prior_filter_kalman:theta_rel', 'theta_rel must be a nonnegative scalar');
end
if ~any(strcmpi(y3_mode, {'a-posteriori', 'one-step-prediction'}))
    error('smoothness_prior_filter_kalman:y3_mode', 'y3_mode must be ''a-posteriori'' or ''one-step-prediction''');
end
y3_predict = strcmpi(y3_mode, 'one-step-prediction');

% Observer canonical form of 1/(1 - z^-1)^order: a holds the binomial coefficients of (1 - z^-1)^order,
% the driving noise enters the last state component and the output is the first one
a = diff([zeros(1, order) 1 zeros(1, order)], order);
a = a(:);
B = [zeros(length(a) - 2, 1); 1];
order = length(a) - 1;
A = [-a(2 : end) [eye(order - 1); zeros(1, order - 1)]];
H = [1 zeros(1, order - 1)];

% Initial state: by default the state of a constant signal equal to x(1)
if isempty(X0)
    X0 = x(1)*cumsum(a(1 : order));
elseif numel(X0) ~= order
    error('smoothness_prior_filter_kalman:X0', 'X0 must have order (%d) elements', order);
end
X0 = X0(:);
% Initial covariance: by default uninformative relative to the signal
% (P0_FACTOR times its power, floored at eps for an all-zero signal)
P0_FACTOR = 1e4;
if isempty(P0)
    P0 = P0_FACTOR*max(mean(x(:).^2), eps)*eye(order);
elseif isscalar(P0)
    P0 = P0*eye(order);
elseif ~(size(P0, 1) == order && size(P0, 2) == order && any(size(P0, 3) == [1 2]) && ndims(P0) <= 3)
    error('smoothness_prior_filter_kalman:P0', 'P0 must be a scalar, an order x order (%d x %d) matrix or an order x order x 2 array', order, order);
end
PP0 = P0(:, :, end);    % H-infinity filter (second page, if any)
P0 = P0(:, :, 1);
% Each time update adds at most one rank (B*Q*B'), so a P0 of rank below order - 1 leaves the first
% a priori covariances singular and the smoother, which inverts them, impossible
smooth = rank(P0) + 1 >= order;
if ~smooth
    warning('smoothness_prior_filter_kalman:order', 'P0 has rank %d < order - 1 = %d: the a priori covariance of the first samples is singular, so the smoother outputs y2 and PSmoothed are NaN', rank(P0), order - 1);
end

Xminus = X0;
Pminus = P0;
N = length(x);
alpha = ones(1, N);
mem1 = ones(1, wlen); % recent normalized squared innovations (whiteness monitor)
mem2 = zeros(wlen, 1) + R; % recent squared innovations, initialized at R
Xhat = zeros(order, N);
innovations = zeros(1, N);
Phat = zeros(order, order, N);
Xbar = zeros(order, N);
Pbar = zeros(order, order, N);
Kgain = zeros(order, N);
Q0 = Q;
norm_x = norm(x);

% Forward filtering: measurement update, noise adaptation, time update
for k = 1 : N
    Xbar(:, k) = Xminus;
    Pbar(:, :, k) = Pminus;

    Yminus = H*Xminus;
    M = H*Pminus*H' + R;
    K = Pminus*H'/M;                                            % Kalman gain
    Pplus = (eye(order) - K*H)*Pminus*(eye(order) - K*H)' + K*R*K'; % Joseph form (stays positive semidefinite)
    innovations(k) = x(k) - Yminus;
    Xplus = Xminus + K*innovations(k);

    if gamma < 1                                                % observation variance adaptation
        mem2 = [innovations(k).^2 ; mem2(1 : end - 1)];
        R = gamma*R + (1 - gamma)*mean(mem2);
    end
    if Qadapt                                                   % model variance adaptation
        % Q0 times the power of the last wlen + 1 samples relative to the power of the whole record
        indx = max(k - wlen, 1) : k;
        if norm_x > 0 % an all-zero record has no power ratio: Q stays at Q0
            Q = Q0*(sqrt(length(x)/length(x(indx)))*norm(x(indx))/norm_x)^2;
        end
    end

    mem1 = [innovations(k)^2/M , mem1(1 : end - 1)];            % innovation whiteness monitor
    alpha(k) = mean(mem1);

    Xminus = A*Xplus;
    Pminus = A*Pplus*A' + B*Q*B';

    Xhat(:, k) = Xplus;
    Phat(:, :, k) = Pplus;
    Kgain(:, k) = K;
end

% Backward smoothing (Rauch-Tung-Striebel); NaN when the a priori covariances are singular
if smooth
    PSmoothed = zeros(size(Phat));
    X = zeros(size(Xhat));
    PSmoothed(:, :, N) = Phat(:, :, N);
    X(:, N) = Xhat(:, N);
    for k = N - 1 : -1 : 1
        S = Phat(:, :, k) * A' / Pbar(:, :, k + 1); % smoother gain
        X(:, k) = Xhat(:, k) + S * (X(:, k + 1) - Xbar(:, k + 1));
        PSmoothed(:, :, k) = Phat(:, :, k) - S * (Pbar(:, :, k + 1) - PSmoothed(:, :, k + 1)) * S';
    end
else
    PSmoothed = nan(size(Phat));
    X = nan(size(Xhat));
end

y1 = H * Xhat;
y2 = H * X;

if nargout < 8
    return
end

% H-infinity filter (Simon, 2006) with L = H, S = 1, theta = theta_rel/R; it continues the R and Q adaptation
% of the Kalman filter. XX is the one-step prediction x(k+1|k) and XXpost the a posteriori estimate x(k|k).
XXhat = zeros(order, N);
PPhat = zeros(order, order, N);
KKgain = zeros(order, N);
S = 1;
LL = H;
n_fail = 0;      % samples where the H-infinity filter does not exist
k_fail = 0;      % the first of them
XX = X0;
P = PP0;
margin = zeros(order, N);
for k = 1 : N
    if gamma < 1
        mem2 = [innovations(k).^2 ; mem2(1 : end - 1)];
        R = gamma*R + (1 - gamma)*mean(mem2);
    end
    if Qadapt
        indx = max(k - wlen, 1) : k;
        if norm_x > 0
            Q = Q0*(sqrt(length(x)/length(x(indx)))*norm(x(indx))/norm_x)^2;
        end
    end
    % Bound in units of 1/x^2: relative to the current R (theta*R = theta_rel), or the legacy absolute 1
    if theta_legacy
        theta = 1;
    else
        theta = theta_rel/R;
        % Existence condition P^-1 - theta*L'*S*L + H'*H/R > 0; with L = H, S = 1 it is det(M) > 0.
        % Where it fails (or R = 0 leaves theta undefined) the Kalman update (theta = 0) is used.
        if ~((1/R - theta)*(H*P*H') > -1)
            theta = 0;
            n_fail = n_fail + 1;
            if k_fail == 0, k_fail = k; end
        end
    end
    % Gain and Riccati-like update of the H-infinity filter
    Sbar = LL'*S*LL;
    M = eye(order) - theta*Sbar*P + H'/R*H*P;
    K = (P/M)*H'/R;
    innov = x(k) - H*XX;
    XXpost = XX + K*innov; % a posteriori estimate x(k|k)
    XX = A*XX + A*K*innov; % prediction x(k+1|k) = A*x(k|k), in the legacy form (same rounding)
    P = A*(P/M)*A' + B*Q*B';
    if y3_predict
        XXhat(:, k) = XX;
    else
        XXhat(:, k) = XXpost;
    end
    PPhat(:, :, k) = P;
    KKgain(:, k) = K;
end
y3 = H * XXhat;
if n_fail > 0
    warning('smoothness_prior_filter_kalman:hinfExistence', 'smoothness_prior_filter_kalman: the H-infinity filter does not exist (theta_rel = %g is too large) at %d sample(s), first at sample %d; the Kalman update was used there', theta_rel, n_fail, k_fail);
end
end
