function [y, e, P] = adaptive_filter_rls(x, d, p, lambda, delta)
% adaptive_filter_rls - Exponentially weighted recursive least squares (RLS) adaptive FIR filter.
%   Adapts the p weights w of an FIR filter so that its output w'*u(n),
%   with u(n) = [x(n), x(n-1), ..., x(n-p+1)]', tracks the desired signal
%   d(n) in the least squares sense, with the past errors weighted by
%   lambda^(n-i) (an effective memory of about 1/(1 - lambda) samples).
%   Typical uses are system identification and adaptive noise cancellation,
%   e.g. removing from a biosignal d the part that is linearly predictable
%   from a reference channel x (power-line or maternal ECG references).
%
%   At each sample, with gamma = 1/lambda (Haykin, Ch. 13):
%       k(n)  = gamma*P(n-1)*u(n) / (1 + gamma*u(n)'*P(n-1)*u(n))   (gain)
%       xi(n) = d(n) - w(n-1)'*u(n)                                  (a priori error)
%       w(n)  = w(n-1) + k(n)*xi(n)
%       P(n)  = gamma*P(n-1) - gamma*k(n)*u(n)'*P(n-1)
%   P(n) is the inverse of the exponentially weighted input correlation
%   matrix. RLS is a Kalman filter of the weight vector (state transition
%   lambda^(-1/2), no process noise, unit measurement noise variance), so
%   P is also the weight-error covariance of that model. The recursion
%   starts at the first full regressor (n = p) from w = 0 and
%   P = I/delta: a small delta (a weak prior) gives fast initial
%   convergence.
%
% Syntax:
%   [y, e, P] = adaptive_filter_rls(x, d, p, lambda, delta)
%
% Inputs:
%   x: Input (reference) signal, vector of length T (any orientation; any
%       amplitude unit).
%   d: Desired signal, vector of length T (any orientation; any amplitude unit).
%   p: Filter order (number of taps), p >= 1.
%   lambda: Forgetting factor (dimensionless), 0 < lambda <= 1 (1: growing window, no
%       forgetting).
%   delta: Regularization factor of the initial matrix P = I/delta,
%       delta > 0 (units of x^2).
%
% Outputs:
%   y: A priori estimation error xi(n) = d(n) - w(n-1)'*u(n), 1 x T row
%       vector (units of d; zero for the first p - 1 samples).
%   e: Filter output d - y = w(n-1)'*u(n), the a priori estimate of the
%       desired signal d, 1 x T row vector (units of d; equal to d for the first
%       p - 1 samples).
%   P: Inverse correlation matrices (weight-error covariances), p x p x T
%       (units of 1/x^2);
%       the first p - 1 slices hold the initial I/delta.
%
% Notes:
%   The output names are those of the first release: y is the error of the
%   filter (xi(n) in the reference) and e its output (the estimate of d),
%   not the reverse. In noise cancellation, y is the cleaned signal.
%
% Example:
%   % Identify a 3-tap FIR system from its noisy output
%   x = randn(1, 2000);
%   d = filter([0.5, -0.3, 0.2], 1, x) + 0.01*randn(1, 2000);
%   [y, e] = adaptive_filter_rls(x, d, 3, 0.999, 1e-2);
%
% References:
%   S. Haykin, Adaptive Filter Theory, 3rd ed., Prentice Hall, 1996,
%   Chapter 13 (recursive least squares).
%
% Revision History:
%   2020: First release
%   2023: Renamed from deprecated version RLS()
%   2026: Renamed from rls (purpose-based names); rls remains as a deprecated
%       wrapper
%   2026: Recursion start fixed: the previous weights and covariance were
%       read from storage initialized only at sample 1, so the filter did not
%       adapt for p >= 3 and failed for p = 1; it now starts from w = 0 and
%       P = I/delta at the first full regressor (unchanged for p = 2). Help:
%       the outputs described as they are (y the a priori error, e the
%       filter output)
%   2026 (v5.1.0): For a record shorter than p - 1 samples P has T slices,
%       as documented and as in Python (it grew to p - 1 slices).
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = x(:)';
d = d(:)';
T = length(x);
P = zeros(p, p, T); % inverse correlation matrices
K = zeros(p, T);    % gains
w = zeros(p, T);    % filter weights
y = zeros(1, T);    % a priori errors

% Exponentially weighted RLS from w = 0 and P = I/delta at the first full
% regressor; the previous weights and matrix are carried in w_prev, P_prev.
gamma = 1 / lambda;
P_prev = eye(p) / delta;
w_prev = zeros(p, 1);
for n = p : T
    u = x(n : - 1 : n - p + 1)';    % regressor [x(n), ..., x(n-p+1)]'
    K(:, n) = gamma * P_prev * u / (1 + gamma * u' * P_prev * u);    % gain vector
    y(n) = d(n) - w_prev' * u;    % a priori estimation error
    w(:, n) = w_prev + K(:, n) * y(n);    % weights corrected along the gain
    P(:, :, n) = gamma * P_prev - gamma * (K(:, n) * u') * P_prev;    % Riccati update of the inverse correlation matrix
    P_prev = P(:, :, n);
    w_prev = w(:, n);
end
n0 = min(p - 1, T); % a record shorter than p - 1 samples has only T slices
P(:, :, 1 : n0) = repmat(eye(p) / delta, 1, 1, n0); % samples before the first full regressor keep the initial matrix

e = d - y;  % filter output (the a priori estimate of d)
