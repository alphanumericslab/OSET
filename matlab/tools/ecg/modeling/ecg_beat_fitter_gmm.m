function [params, model, error_pct, info] = ecg_beat_fitter_gmm(ecg_beat, phase, init_params, varargin)
% ecg_beat_fitter_gmm - Fit a sum of Gaussian kernels in the cardiac phase domain to an ECG beat.
%
%   Least-squares fit of the phase-domain Gaussian mixture model of the ECG
%   (the model of ecg_gen_from_phase and of the dynamical ECG model of
%   McSharry et al., 2003),
%       x(phase) = sum_i alpha_i * exp(-dtheta_i^2 / (2*b_i^2)),
%       dtheta_i = mod(phase - theta_i + pi, 2*pi) - pi,
%   where alpha_i, b_i and theta_i are the amplitude, angular width and
%   center phase of kernel i. Each ECG wave (P, Q, R, S, T) is described by
%   one or more kernels; fitting them to an average beat gives the
%   parameters of synthetic ECG generators and of model-based ECG filters
%   (Sameni et al., 2007).
%
%   The fit is a Levenberg-Marquardt algorithm (Levenberg, 1944; Marquardt,
%   1963) with the analytic Jacobian of the model. At each iteration the
%   damped normal equations (J'J + lambda*D) dp = -J'r, with D = diag(J'J)
%   (Marquardt's scaling), give a step that is projected onto the box [lb,
%   ub]. A step is accepted only if it lowers the sum of squared errors;
%   otherwise lambda is multiplied by 10 (toward a short gradient step).
%   After an accepted step lambda is divided by 10 (toward a Gauss-Newton
%   step). The iterations stop on a small relative step, a small relative cost
%   decrease, the iteration limit, or when no step lowers the cost (lambda >=
%   1e12). The same algorithm is implemented in MATLAB and Python, so both
%   give the same parameters; no toolbox is needed. Used by
%   ecg_beat_fitter_gmm_gui (interactive kernel placement),
%   ecg_beat_fitter_gmm_optimize, ecg_beat_fitter_gmm_auto and
%   ecg_beat_fitter_gmm_auto_segments.
%
% Syntax:
%   [params, model, error_pct, info] = ecg_beat_fitter_gmm(ecg_beat, phase, init_params)
%   [params, model, error_pct, info] = ecg_beat_fitter_gmm(ecg_beat, phase, init_params, options)
%
% Inputs:
%   ecg_beat: ECG beat (vector, any orientation; any amplitude unit), e.g. the mean beat of
%       avg_beat_calculator_phase_domain.
%   phase: Cardiac phase (rad, in [-pi, pi]) of each sample of ecg_beat
%       (same length).
%   init_params: Initial parameters [alpha_1..L, b_1..L, theta_1..L]: kernel
%       amplitudes (units of ecg_beat), widths (rad) and centers (rad);
%       vector of length 3*L.
%   options (optional): Structure with the fields (all optional; [] or a
%       missing field gives the default):
%       lb, ub: Lower and upper bounds of the parameters (vectors of the
%           length of init_params, rows or columns, or scalars; units of
%           init_params; another length is an error). Default: -Inf and Inf.
%       max_iter: Maximum number of iterations. Default: 200.
%       tol_x: Relative parameter step tolerance. Default: 1e-8.
%       tol_fun: Relative cost decrease tolerance. Default: 1e-10.
%
% Outputs:
%   params: Fitted parameters [alpha_1..L, b_1..L, theta_1..L] (row vector):
%       amplitudes (units of ecg_beat), widths (rad) and centers (rad).
%   model: The fitted model, ecg_gen_from_phase(params, phase), with the
%       orientation and units of ecg_beat.
%   error_pct: Model error percentage (%), 100*mean((ecg_beat - model).^2)/mean(ecg_beat.^2).
%   info: Structure with the fields iterations, cost (final sum of squared
%       errors, (units of ecg_beat)^2), lambda (final damping factor) and jacobian_sv_ratio
%       (smallest over largest singular value of the Jacobian at the fitted
%       parameters; 0 when the Jacobian is not finite or has more columns
%       than rows). A ratio near the machine precision means the parameters
%       are not unique (e.g. a kernel so wide that it is a constant).
%
% Notes:
%   - The initial parameters are first projected onto [lb, ub].
%   - Only b_i^2 enters the model, so without a lower bound on the widths a
%     kernel may end with a negative width (same kernel as |b_i|); a zero
%     width gives a non-finite Jacobian.
%   - The phase distance is fully wrapped to [-pi, pi) (mod), as in
%     ecg_gen_from_phase, so the fitted model is the one ecg_gen_from_phase
%     re-synthesises: the model is 2*pi-periodic in the phase, a kernel
%     centered near +pi also covers the start of the beat (phase near -pi),
%     and a center theta_i outside [-pi, pi) is the same kernel as
%     theta_i + 2*pi*k (k integer).
%
% Example:
%   % Fit five kernels (P, Q, R, S, T) to a synthetic beat
%   phase = linspace(-pi, pi, 500);
%   p_true = [0.1 -0.1 1 -0.15 0.3, 0.2 0.08 0.1 0.08 0.4, -1.2 -0.2 0 0.2 1.6];
%   x = ecg_gen_from_phase(p_true, phase) + 0.01 * randn(size(phase));
%   p0 = [0.1 -0.1 0.9 -0.1 0.2, 0.25 0.1 0.12 0.1 0.35, -1.1 -0.25 0 0.25 1.5];
%   [params, model, error_pct] = ecg_beat_fitter_gmm(x, phase, p0);
%   plot(phase, x, phase, model);
%
% References:
%   P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A
%   dynamical model for generating synthetic electrocardiogram signals,"
%   IEEE Transactions on Biomedical Engineering, vol. 50, no. 3,
%   pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.
%   R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear
%   Bayesian filtering framework for ECG denoising," IEEE Transactions on
%   Biomedical Engineering, vol. 54, no. 12, pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.
%   K. Levenberg, "A method for the solution of certain non-linear problems
%   in least squares," Quarterly of Applied Mathematics, vol. 2, no. 2,
%   pp. 164-168, 1944, doi:10.1090/qam/10666.
%   D. W. Marquardt, "An algorithm for least-squares estimation of nonlinear
%   parameters," Journal of the Society for Industrial and Applied
%   Mathematics, vol. 11, no. 2, pp. 431-441, 1963, doi:10.1137/0111030.
%
% Revision History:
%   2026: First release (replaces the nlinfit and lsqnonlin fits of the
%       legacy ECGBeatFitter, ECGBeatFitterAuto and ECGOptimizeModel); info
%       reports the singular value ratio of the Jacobian at the fitted
%       parameters (jacobian_sv_ratio).
%   2026: Phase distance fully wrapped (mod), as in ecg_gen_from_phase,
%       which re-synthesises the fitted parameters; the legacy rem cut the
%       kernels near +-pi at the phase wrap.
%   2026 (v5.1.0): The bounds lb and ub are accepted as rows or columns (a
%       column failed with an unrelated error); a length other than 1 or
%       that of init_params gives a clear error.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Options and default settings
opts = struct;
if nargin > 3 && ~isempty(varargin{1})
    opts = varargin{1};
end
x = ecg_beat(:)';
phase = phase(:)';
p = init_params(:)';
n_params = length(p);
if mod(n_params, 3) ~= 0
    error('init_params must have 3*L elements [alpha, b, theta].');
end
lb = expand_bound(get_option(opts, 'lb', -inf), n_params, 'lb');
ub = expand_bound(get_option(opts, 'ub', inf), n_params, 'ub');
max_iter = get_option(opts, 'max_iter', 200);
tol_x = get_option(opts, 'tol_x', 1e-8);
tol_fun = get_option(opts, 'tol_fun', 1e-10);

% Start from the initial point projected onto the box constraints
p = min(max(p, lb), ub);
[r, J] = residual_jacobian(p, x, phase);
cost = sum(r.^2);
lambda = 1e-3; % initial damping: close to a Gauss-Newton step
it = 0;
while it < max_iter
    it = it + 1;
    % Normal equations; Marquardt's scaling D makes the damping invariant to
    % the parameter units (eps keeps D invertible for an inactive parameter)
    A = J' * J;
    g = J' * r';
    D = diag(diag(A) + eps);
    % Increase the damping until the projected step lowers the cost
    accepted = false;
    while ~accepted && lambda < 1e12
        dp = -((A + lambda * D) \ g)';
        p_new = min(max(p + dp, lb), ub);
        r_new = residual_jacobian(p_new, x, phase);
        cost_new = sum(r_new.^2);
        if cost_new < cost
            accepted = true;
        else
            lambda = 10 * lambda;
        end
    end
    if ~accepted
        break % no descent step left: local minimum within the bounds
    end
    step = p_new - p;
    decrease = cost - cost_new;
    p = p_new;
    [r, J] = residual_jacobian(p, x, phase);
    cost = cost_new;
    lambda = max(lambda / 10, 1e-12); % success: move toward Gauss-Newton
    % Stop on a small relative step or a small relative cost decrease
    if all(abs(step) <= tol_x * (abs(p) + tol_x)) || decrease <= tol_fun * cost
        break
    end
end

params = p;
model = ecg_gen_from_phase(params, phase);
error_pct = 100 * mean((x - model).^2) / mean(x.^2);
% Conditioning of the fit: J is the Jacobian at the fitted parameters.
% A non-finite Jacobian (zero width) or more parameters than samples is singular.
sv_ratio = 0;
if all(isfinite(J(:))) && size(J, 1) >= size(J, 2)
    sv = svd(J);
    if sv(1) > 0
        sv_ratio = sv(end) / sv(1);
    end
end
info = struct('iterations', it, 'cost', cost, 'lambda', lambda, 'jacobian_sv_ratio', sv_ratio);
% Model in the orientation of the input beat
if iscolumn(ecg_beat)
    model = model';
end
end

function [r, J] = residual_jacobian(p, x, phase)
% Residual r = model - data (row vector) and its analytic Jacobian
% (length(phase) x 3L, columns ordered as p = [alpha, b, theta]). With
% g_j = exp(-dtheta_j^2 / (2 b_j^2)): dx/dalpha_j = g_j,
% dx/db_j = alpha_j g_j dtheta_j^2 / b_j^3 and
% dx/dtheta_j = alpha_j g_j dtheta_j / b_j^2 (dtheta_j decreases with theta_j).
L = length(p) / 3;
alpha = p(1 : L);
b = p(L + 1 : 2*L);
theta = p(2*L + 1 : 3*L);
model = zeros(size(phase));
J = zeros(length(phase), 3*L);
for j = 1 : L
    dtheta = mod(phase - theta(j) + pi, 2*pi) - pi; % wrapped to [-pi, pi)
    g = exp(-dtheta.^2 ./ (2 * b(j)^2));
    model = model + alpha(j) * g;
    if nargout > 1
        J(:, j) = g';                                           % d/d alpha
        J(:, L + j) = (alpha(j) * g .* dtheta.^2 / b(j)^3)';    % d/d b
        J(:, 2*L + j) = (alpha(j) * g .* dtheta / b(j)^2)';     % d/d theta
    end
end
r = model - x;
end

function v = expand_bound(v, n, name)
% Bound as a row of n values: a scalar is repeated, a vector of n values
% (row or column) is used as given.
v = v(:)';
if isscalar(v)
    v = v .* ones(1, n);
elseif length(v) ~= n
    error('ecg_beat_fitter_gmm:bounds', 'options.%s must be a scalar or have the length of init_params (%d).', name, n);
end
end

function v = get_option(opts, name, default)
% Field of opts, or the default when the field is missing or empty.
if isfield(opts, name) && ~isempty(opts.(name))
    v = opts.(name);
else
    v = default;
end
end
