function y = smoothness_prior_filter_tikhonov(x, diff_order_or_filter_coefs, lambda)
% smoothness_prior_filter_tikhonov - Smoothing by Tikhonov regularization with a smoothness prior (offline, zero-phase).
%   Each channel x is replaced by the signal y that solves the regularized
%   least squares problem
%
%       y_opt = argmin_y ||x - y||^2 + lambda*||D*y||^2,
%
%   whose solution is y_opt = (I + lambda*D'*D)^(-1) * x, where D is the
%   (N - L + 1) x N Toeplitz matrix that applies the filter h of length L
%   to y (the N - L + 1 outputs that need no padding). With a scalar order
%   d, h is the d-th order difference (d = 2: h = [1 -2 1], penalizing the
%   curvature of y), so large lambda gives smooth outputs and lambda = 0
%   returns x. Away from the ends, the smoother acts as a zero-phase
%   lowpass filter of frequency response 1/(1 + lambda*|H(f)|^2); for the
%   d-th difference |H(f)|^2 = (2*sin(pi*f))^(2*d), so the gain is 1/2
%   (-6 dB) at the frequency fc (normalized by the sampling frequency)
%   where lambda*(2*sin(pi*fc))^(2*d) = 1. Unlike a recursive filter, the
%   solution handles the record ends without transients. Typical uses are baseline wander estimation of ECG (large
%   lambda) and the smoothing of spectra or trends. D'*D is banded, so the
%   system is solved as a sparse banded system, in O(N) time and memory.
%
% Syntax:
%   y = smoothness_prior_filter_tikhonov(x, diff_order_or_filter_coefs, lambda)
%
% Inputs:
%   x: Input signal, channels x samples, or a vector (row or column) for a
%       single channel. Any amplitude unit.
%   diff_order_or_filter_coefs: Difference order d (scalar, e.g. 2) or the
%       coefficients h of the smoothness filter (vector).
%   lambda: Regularization (penalty) factor, lambda >= 0 (dimensionless for a
%       difference order).
%
% Outputs:
%   y: Smoothed signal, the size of x (full, not sparse). Units of x.
%
% Example:
%   % ECG baseline wander estimate (fs = 500 Hz) and its removal; lambda =
%   % 1e9 puts the half-gain frequency near 0.45 Hz for d = 2
%   bl = smoothness_prior_filter_tikhonov(ecg, 2, 1e9);
%   ecg_bc = ecg - bl;
%
% References:
%   R. Sameni, "Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising",
%   Signal Processing, vol. 133, pp. 52-63, 2017,
%   doi:10.1016/j.sigpro.2016.10.019.
%
% Revision History:
%   2020: First release
%   2023: Renamed from deprecated version TikhonovRegularization
%   2026: Renamed from tikhonov_regularization (purpose-based names); tikhonov_regularization
%       remains as a deprecated wrapper
%   2026: Sparse (banded) system matrix: the dense N x N matrix limited the
%       signal length (same solution to rounding)
%   2026: A column vector is accepted as one channel and returned as a
%       column (it failed before), as in Python
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Smoothness filter: the d-th difference of a unit impulse (e.g. [1 -2 1]
% for d = 2), or the given coefficients
if isscalar(diff_order_or_filter_coefs)
    h = diff([zeros(1, diff_order_or_filter_coefs), 1, zeros(1, diff_order_or_filter_coefs)], diff_order_or_filter_coefs);
else
    h = diff_order_or_filter_coefs;
end

is_column = iscolumn(x);   % a column vector is one channel, returned as a column
if is_column
    x = x.';
end

L = length(h);
N = size(x, 2);
D = spdiags(repmat(h(:)', N - L + 1, 1), 0 : L - 1, N - L + 1, N);   % h applied to each full window: banded Toeplitz, (N-L+1) x N
F = (lambda * (D' * D) + speye(N));   % I + lambda*D'*D, sparse and banded

y = x / F;   % each row y = x*F^(-1) (F symmetric)
if is_column
    y = y.';
end
