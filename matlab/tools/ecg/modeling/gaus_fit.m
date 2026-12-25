function [p, varargout] = gaus_fit(t, x, p0, lb, ub, varargin)
% gaus_fit - Fit a sum of Gaussian kernels to data (maximum likelihood or Bayesian).
%
%   Fits the model g(t) = sum_k a_k * exp(-(t - c_k)^2 / (2 * b_k^2)) of
%   gaus_val to the samples x(t), for example a single ECG beat or the
%   segment of a wave (P, QRS, T) used for QT-interval estimation.
%
%   Maximum likelihood: with additive white Gaussian noise, the ML estimate
%   is the bounded nonlinear least-squares solution
%       min_p  sum_n (g(t_n; p) - x_n)^2,   lb <= p <= ub.
%   Bayesian (maximum a posteriori): with a Gaussian prior N(PrMu, PrCov) on
%   the parameters and noise variance PstVar, the MAP estimate minimizes
%       sum_n (g(t_n; p) - x_n)^2 / PstVar + (p - PrMu)' * inv(PrCov) * (p - PrMu),
%   written as one least-squares problem by appending the whitened prior
%   residual sqrtm(PrCov) \ (p - PrMu) to the data residual.
%   Both are solved by lsqnonlin (trust-region-reflective) with the analytic
%   Jacobian of gaus_grad. The kernels are returned sorted by center.
%
% Syntax:
%   [p, varargout] = gaus_fit(t, x, p0, lb, ub)
%   [p, varargout] = gaus_fit(t, x, p0, lb, ub, options)
%   [p, varargout] = gaus_fit(t, x, p0, lb, ub, PrMu, PrCov, PstVar)
%   [p, varargout] = gaus_fit(t, x, p0, lb, ub, PrMu, PrCov, PstVar, options)
%
% Inputs:
%   t: Time samples (vector, any orientation; same unit as the widths and
%       centers).
%   x: Data samples (vector, same length as t; any amplitude unit).
%   p0: Initial parameters: a 3 x K matrix with one kernel per column (rows:
%       amplitude a (units of x), width b and center c (units of t)), or the
%       vector [a1 b1 c1 a2 b2 c2 ...].
%   lb: Lower bounds of the parameters (same layout as p0; [] for none).
%   ub: Upper bounds of the parameters (same layout as p0; [] for none).
%   options (optional): Structure of lsqnonlin options (optimoptions field
%       names); each field given replaces the default. Default: 'Display'
%       'off' and 'SpecifyObjectiveGradient' true (analytic Jacobian).
%   PrMu: Mean of the Gaussian prior of the parameters (3K vector, same
%       order and units as p0(:)).
%   PrCov: Covariance matrix of the prior (3K x 3K, positive definite;
%       products of the units of p0).
%   PstVar: Variance of the additive observation noise (scalar, (units of
%       x)^2).
%   PrMu, PrCov and PstVar are given together (Bayesian fit) or not at all.
%
% Outputs:
%   p: Estimated parameters (units of p0), column vector [a1; b1; c1; a2; b2; c2; ...]
%       with the kernels sorted by ascending center.
%   varargout: The other outputs of lsqnonlin, in order: resnorm, residual,
%       exitflag, output, lambda, jacobian. They follow the parameter order
%       of p0 (before sorting by center).
%
% Requirements:
%   Optimization Toolbox (lsqnonlin, optimoptions)
%
% Example:
%   % Fit one Gaussian to a noisy T wave (t in s)
%   t = (0 : 199)' / 500;
%   x = 0.3 * exp(-(t - 0.2).^2 / (2 * 0.04^2)) + 0.01 * randn(size(t));
%   p = gaus_fit(t, x, [0.2; 0.03; 0.18], [0; 0.005; 0], [1; 0.2; 0.4]);
%
% References:
%   D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based
%   electrocardiogram parameter estimation," IEEE Transactions on Signal
%   Processing, vol. 70, pp. 3181-3192, 2022, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release.
%   2026: Renamed from GausFit (snake_case); GausFit remains as a deprecated
%       wrapper. PrMu and PrCov without PstVar give an explicit error (the
%       call failed with "Unrecognized function or variable 'options0'").
%       The analytic Jacobian is used by default (SpecifyObjectiveGradient).
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

p0 = p0(:);
t = t(:);
x = x(:);
lb = lb(:);
ub = ub(:);
NumGaus = length(p0) / 3;

% Every kernel needs an amplitude, a width and a center
if round(NumGaus) ~= NumGaus
    error('Wrong number of parameters in p0!')
end

% One trailing input is the options structure (ML); three or four are the prior (Bayesian)
if length(varargin) <= 1 % Maximum Likelihood
    ML = true;
    Bys = false;
elseif length(varargin) >= 3 % Bayesian
    ML = false;
    Bys = true;
    PrMu = varargin{1};
    PrMu = PrMu(:);
    PrCov = varargin{2};
    PstVar = varargin{3};
else
    error('gaus_fit: give PrMu, PrCov and PstVar (Bayesian fit) or none of them.');
end

% The options structure is the last input when there is one
if nargin == 5 || nargin == 8
    options0 = struct;
elseif nargin == 6 || nargin == 9
    options0 = varargin{end};
end

if isempty(options0)
    options0 = struct;
end

% Residual (and Jacobian) of the chosen criterion
if ML % Maximum Likelihood
    fun = @(p)(MlFun(t, p, x));
elseif Bys % Bayesian
    fun = @(p)(BysFun(t, p, x, PstVar, PrCov, PrMu));
end

% Defaults, overridden field by field by the user options
options = optimoptions(@lsqnonlin, 'Display', 'off', 'SpecifyObjectiveGradient', true); % analytic Jacobian (MlFun/BysFun)
options = optionsmerge(options, options0);

% Bounded nonlinear least squares
[p, varargout{1:6}] = lsqnonlin(fun, p0, lb, ub, options);

% Report the kernels in temporal order (ascending centers)
p = reshape(p, 3, []);
[~, I] = sort(p(3, :));
p = p(:, I);
p = p(:);
end

function [F, J] = MlFun(t, p, x)
% Maximum-likelihood residual (model - data) and its Jacobian
% (length(t) x length(p)).
    F = gaus_val(t, p) - x;
    if nargout > 1
        J = gaus_grad(t, p)';
    end
end

function [F, J] = BysFun(t, p, x, PstVar, PrCov, PrMu)
% MAP residual: the data residual scaled by the noise standard deviation,
% stacked on the prior residual whitened by the square root of the prior
% covariance, so that its squared norm is twice the negative log-posterior (up to
% constants). The Jacobian of the prior part is the constant inv(sqrtm(PrCov)).
    F = ([(gaus_val(t, p) - x) ./ sqrt(PstVar) ; sqrtm(PrCov) \ (p - PrMu)]);
    if nargout > 1
        J = [gaus_grad(t, p)' ./ sqrt(PstVar) ; inv(sqrtm(PrCov))];
    end
end

function options = optionsmerge(options1, options2)
% Copy every field of options2 into options1 (user options override the
% defaults).
FN = fieldnames(options2);
for i = 1 : length(FN)
    eval(['options1.' FN{i} ' = options2.' FN{i} ';'])
end
options = options1;
end
