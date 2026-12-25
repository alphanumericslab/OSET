function y = ecg_den_lti_smoother(x, varargin)
% ecg_den_lti_smoother - Linear time invariant (LTI) ECG denoising based
%   on penalized least squares with smoothness priors (Tikhonov regularization).
%
%   Each channel x is smoothed by the y that minimizes
%     ||x - y||^2 + lambda * ||h * y||^2   (mode 0), or
%     ||h * y||^2 + gamma * ||x - y||^2    (mode 1),
%   where h * y is the convolution of y with a high-pass "roughness" filter
%   h (by default the second-order difference, so the penalty is the
%   energy of the second derivative). For long signals the minimizer is
%   the LTI filter Y(z) = X(z) / (1 + lambda * Phi(z)) (mode 0) or
%   gamma * X(z) / (Phi(z) + gamma) (mode 1), with Phi(z) = H(z) H(1/z)
%   the autocorrelation of h. The denominator is a symmetric polynomial
%   whose roots come in reciprocal pairs; its roots inside the unit circle
%   give a stable causal factor p(z), and running 1/p(z) forward and
%   backward (filtfilt) realizes the noncausal zero-phase smoother. The
%   numerator sum(p) sets the gain at DC to one, so the baseline level of
%   the ECG is preserved. Larger lambda (smaller gamma) gives a smoother
%   output with a lower cut-off frequency.
%
% Syntax:
%   y = ecg_den_lti_smoother(x, filter_param, SmoothnessFactor, mode, stable_pole_mag_th)
%
% Inputs:
%   x: Matrix of input ECG data (channels x samples), or a vector (any
%       amplitude unit).
%   filter_param: Either the filter impulse response (h) or the difference
%       order (scalar). If an order is given, h is the finite difference
%       filter of that order. Default: [] (second-order difference).
%   SmoothnessFactor: Non-negative smoothness penalty (lambda in mode 0,
%       gamma in mode 1; dimensionless for a finite-difference h). Default: 1.0, with a warning. Change it by orders
%       of magnitude (positive and negative powers of 10) to see its effect.
%   mode: Mode of operation (default: 0, with a warning):
%       - mode = 0: y^* = argmin_y(||x - y||^2 + lambda*||h * y||^2), fixed smoothness penalty (lambda)
%       - mode = 1: y^* = argmin_y(||h * y||^2 + gamma*||x - y||^2), fixed MSE penalty (gamma)
%   stable_pole_mag_th: Magnitude below which a root of the denominator is
%       considered inside the unit circle (stable) and kept in the causal
%       factor. Default: 0.9999.
%
% Outputs:
%   y: Denoised ECG (same size and units as x).
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%
% Notes:
%   - The signal should not be shorter than the filter length (filtfilt
%     needs three times the filter order).
%   - A mode other than 0 or 1 is an error.
%
% Example:
%   % Smooth a noisy ECG with a second-order difference prior and
%   % lambda = 10:
%   y = ecg_den_lti_smoother(x, 2, 10, 0);
%
% References:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63 (Section 4). https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2015: First release
%   2020: Modified to work with multichannel signals
%   2023: Renamed from deprecated version ECGSmoothnessPriorsDenoiserLTI
%
% Authors:
%   Reza Sameni, 2015-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Roughness filter: the given impulse response or a finite difference of
% the given order (impulse response of the order-th difference operator)
if nargin > 1 && ~isempty(varargin{1})
    filter_param = varargin{1};
    if length(filter_param) == 1
        diff_order = filter_param;
        h = diff([zeros(1, diff_order) 1 zeros(1, diff_order)], diff_order);
    else
        h = filter_param(:)';
    end
else
    diff_order = 2;
    h = diff([zeros(1, diff_order) 1 zeros(1, diff_order)], diff_order);
end

% SmoothnessFactor: default is 1
if nargin > 2 && ~isempty(varargin{2})
    SmoothnessFactor = varargin{2};
else
    SmoothnessFactor = 1;
    warning('Using default SmoothnessFactor = 1.0. Consider specifying the smoothness factor');
end

% mode: default is 0
if nargin > 3 && ~isempty(varargin{3})
    mode = varargin{3};
else
    mode = 0;
    warning('Using default mode = 0. Consider specifying the mode. See the function''s help for details.');
end

% stable_pole_mag_th: default is 0.9999
if nargin > 4 && ~isempty(varargin{4})
    stable_pole_mag_th = varargin{4};
else
    stable_pole_mag_th = 0.9999;
end

% Autocorrelation of h: the coefficients of Phi(z) = H(z) H(1/z), centered
% at midindex (lag zero)
phi = conv(h, h(end:-1:1));
midindex = (length(phi)+1)/2;
% Denominator of the smoother (Section 4 of the cited paper):
% 1 + lambda*Phi(z) (mode 0) or Phi(z) + gamma (mode 1)
if mode == 0 % lambda-based
    gg = phi * SmoothnessFactor;
    gg(midindex) = gg(midindex) + 1;
elseif mode == 1 % gamma-based
    gg = phi;
    gg(midindex) = gg(midindex) + SmoothnessFactor;
end

% Spectral factorization: the roots of the symmetric denominator come in
% reciprocal pairs; those inside the unit circle form the stable causal
% factor p(z), and the forward-backward pass of 1/p(z) gives 1/(p(z)p(1/z))
r = roots(gg);
r_abs = abs(r);
I_causal = r_abs < stable_pole_mag_th;
r_causal = r(I_causal);
p_causal = poly(r_causal);
y = filtfilt(sum(p_causal), p_causal, x')'; % Note: the sqrt(SmoothnessFactor) which should be theoretically multiplied in x in this line is automatically compensated by the sum(p_causal) term
