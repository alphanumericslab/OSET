function [ARCoefsKF , ARCoefsKS] = tvar_identify_kalman(data, order, x0, q, R, p0, alpha)
% tvar_identify_kalman - Time variant auto-regressive (AR) model estimated by Kalman Filter and Kalman Smoother
%
%   The AR coefficients a(n) = [a_1(n) ... a_L(n)]' (L = order) are the
%   Kalman state, a random walk a(n+1) = a(n) + w(n) with cov(w) = q*I, and
%   each sample is the observation
%       yc(n) = -[yc(n-1) ... yc(n-L)] a(n) + v(n),   var(v) = R,
%   where yc = data - mean(data) (MATLAB's AR convention,
%   A(z) = 1 + a_1 z^-1 + ... + a_L z^-L, as aryule/arburg). An AR model
%   describes a zero-mean process, so the sample mean is removed first and
%   the coefficients do not depend on a constant offset of the data. (A
%   slowly varying mean can instead be tracked by augmenting the state with
%   a constant-intercept term; that standard alternative is not implemented
%   here.) The forward Kalman filter tracks the coefficients causally (with
%   an optional forgetting factor alpha) and a Rauch-Tung-Striebel smoother
%   uses the whole record. A typical use is to model a nonstationary noise
%   template (e.g., ECG baseline wander, muscle or electrode-motion noise)
%   and to synthesize new noise by filtering white noise through the
%   time-varying AR model.
%
% Syntax:
%   [ARCoefsKF , ARCoefsKS] = tvar_identify_kalman(data, order, x0, q, R, p0, alpha)
%
% Inputs:
%   data: Template signal used for model training (vector of length N,
%       row or column; no NaN; any amplitude unit)
%   order: AR model order L
%   x0: Initial AR coefficients, e.g., a time-invariant set estimated by a
%       global AR model of the entire signal (vector of length order, row or
%       column, without the leading 1 of aryule/arburg: a(2:end))
%   q: Variance of the per-sample random-walk changes of the AR
%       coefficients (scalar; the coefficients have no units)
%   R: Observation noise variance (variance of the AR innovations of the
%       zero-mean signal; units of data^2)
%   p0: Covariance of the KF initial state: a scalar (times the identity)
%       or an order x order matrix. A large p0 (relative to the squared
%       coefficients) makes the prior uninformative.
%   alpha: KF forgetting factor, 0 < alpha <= 1 (alpha = 1 for the standard
%       KF; alpha < 1 discounts past samples by inflating the covariance)
%   A q or R of zero gives a warning (not an error): with q = 0 the states
%   evolve deterministically and the measurements only correct the initial
%   uncertainty P0 (the gain tends to zero, unless the model is unstable);
%   with R = 0 the measurements are taken as exact.
%
% Outputs:
%   ARCoefsKF: AR coefficients estimated by the Kalman filter, order x N
%   ARCoefsKS: AR coefficients estimated by the Kalman smoother, order x N
%
% Notes:
%   - An error is raised if x0 does not have order elements or p0 is
%     neither a scalar nor order x order.
%   - The first order samples use a regressor padded with zeros (no samples
%     before the start of the record).
%
% Example:
%   % TV-AR(12) model of a noise template, initialized by a global
%   % Yule-Walker model (see examples/modeling/example_ar_noise_synthesis.m)
%   order = 12;
%   a0 = aryule(template, order);
%   q = (0.05*max(abs(a0(2:end))))^2;   % random-walk std: 5% of the largest coefficient
%   [Ahat, Asmoothed] = tvar_identify_kalman(template, order, a0(2:end), q, 1, 1e6*q, 1);
%
% References:
%   H. E. Rauch, F. Tung and C. T. Striebel (1965). Maximum likelihood
%       estimates of linear dynamic systems. AIAA Journal, 3(8), 1445-1450, doi:10.2514/3.3166.
%   S. Haykin (2002). Adaptive Filter Theory, 4th ed., Prentice Hall.
%
% Revision History:
%   2006: First release
%   2023: Renamed from deprecated version TimeVariantAR()
%   2026: Renamed from time_variant_ar_kalman (purpose-based names);
%       time_variant_ar_kalman remains as a deprecated wrapper; renamed again
%       from tvar_kalman to tvar_identify_kalman, for
%       coherence with the other identification tools (no wrapper for
%       tvar_kalman)
%   2026: Row-vector data and x0 accepted (a row x0 errored for order > 1)
%   2026: The AR model is fitted to the zero-mean signal (the global mean was
%       added to the prediction while the regressor used the raw data, so the
%       coefficients depended on the offset)
%   2026: The sizes of x0 and p0 are checked and p0 may be an order x order
%       matrix; a warning when q or R is zero
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%   2026 (v5.1.1): Help and warning text of a zero q or R corrected: with q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Input checks
if all(q(:) == 0)
    warning('tvar_identify_kalman:zeroQ', 'tvar_identify_kalman: q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give q > 0');
end
if all(R(:) == 0)
    warning('tvar_identify_kalman:zeroR', 'tvar_identify_kalman: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
end
if numel(x0) ~= order
    error('tvar_identify_kalman:x0', 'x0 should be a vector of length order');
end
if isscalar(p0)
    p0 = p0 * eye(order);
elseif ~isequal(size(p0), [order, order])
    error('tvar_identify_kalman:p0', 'p0 should be a scalar or an order x order matrix');
end

data = data(:);
data = data - mean(data); % zero-mean signal: the AR model describes a zero-mean process
N = length(data); % Length of the data
A = 1; % random-walk coefficients
Q = q * eye(order);
Wmean = zeros(order, 1);
ARCoefsKF = zeros(order, N);
Xminus = x0(:);
Pminus = p0;

Pbar = zeros(order, order, N);
Phat = zeros(order, order, N);
Xhat = zeros(order, N);
Xbar = zeros(order, N);

% Kalman filter; the priors (Xbar, Pbar) and posteriors (Xhat, Phat) are
% stored for the smoother
for i = 1:N
    Pbar(:, :, i) = Pminus;
    Xbar(:, i) = Xminus;

    % Regressor of the past order samples (zero-padded at the start)
    if (i < order + 1)
        H = [-data(i - 1:-1:1)' zeros(1, order - i + 1)];
    else
        H = -data(i - 1:-1:i - order)';
    end

    Yminus = H * Xminus; % prediction of the zero-mean sample
    inov = data(i) - Yminus;

    % Gain and Joseph-form covariance update; dividing by alpha inflates the
    % covariance (forgetting factor)
    K = Pminus * H' / (H * Pminus * H' + alpha * R);
    Pplus = ((eye(order) - K * H) * Pminus * (eye(order) - K * H)' + K * R * K') / alpha;
    Xplus = Xminus + K * inov; % A posteriori state estimate

    Xminus = A * Xplus + Wmean; % State update
    Pminus = A * Pplus * A' + Q;

    ARCoefsKF(:, i) = Xplus;
    Phat(:, :, i) = Pplus;
    Xhat(:, i) = Xplus;
end

% Rauch-Tung-Striebel smoother (backward pass)
PSmoothed = zeros(size(Phat));
X = zeros(size(Xhat));
PSmoothed(:, :, N) = Phat(:, :, N);
X(:, N) = Xhat(:, N);
for k = N - 1:-1:1
    S = Phat(:, :, k) * A' / Pbar(:, :, k + 1);
    X(:, k) = Xhat(:, k) + S * (X(:, k + 1) - Xbar(:, k + 1));
    PSmoothed(:, :, k) = Phat(:, :, k) - S * (Pbar(:, :, k + 1) - PSmoothed(:, :, k + 1)) * S';
end

ARCoefsKS = X;
