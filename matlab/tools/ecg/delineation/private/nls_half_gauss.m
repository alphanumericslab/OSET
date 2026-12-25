function [q, fun] = nls_half_gauss(t, seg, sgn, q0, lb, ub)
% nls_half_gauss - Bounded nonlinear least-squares fit of one half-Gaussian (centre, width, amplitude, level).
%
%   Refines the grid fit of one side of a wave in the 'nls' option of
%   half_gaussian_bounds, letting the centre move away from the sampled peak.
%   The model is d + A exp(-u^2 / (2 s^2)), u = t - c on its own side of the
%   centre (sgn (t - c) > 0) and 0 on the other side (flat at its peak). The
%   Python reference uses scipy.optimize.least_squares (trust-region
%   reflective, 2-point Jacobian); this port uses a projected
%   Levenberg-Marquardt iteration with the analytic Jacobian and an active
%   set at the bounds (the Optimization Toolbox is not required). Both
%   converge to the same local minimum within the solvers' tolerances, not
%   bit for bit. The iteration stops when no damped step lowers the cost, or
%   when the relative decrease of the cost or the relative step reaches
%   rounding level (at most 1000 outer iterations).
%
% Syntax:
%   [q, fun] = nls_half_gauss(t, seg, sgn, q0, lb, ub)
%
% Inputs:
%   t: Time from the wave's peak (samples), vector.
%   seg: The segment, vector of the length of t.
%   sgn: +1 for the right half, -1 for the left one.
%   q0: Starting point [c, s, A, d].
%   lb, ub: Lower and upper bounds (4 entries each, may be +/-inf).
%
% Outputs:
%   q: The solution [c, s, A, d].
%   fun: The residuals at the solution (row vector).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version (half_gaussian_bounds).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

t = double(t(:)');
seg = double(seg(:)');
% Start inside the box; damped Gauss-Newton steps are accepted when they lower the sum of squared residuals.
q = min(max(double(q0(:)'), lb), ub);
[r, J] = res_jac(q);
cost = sum(r.^2);
mu = 1e-3;
for it = 1 : 1000
    g = J' * r'; % gradient of the half sum of squares
    % Active set: a variable at a bound whose descent direction leaves the box is frozen.
    free = ~((q <= lb & g' > 0) | (q >= ub & g' < 0));
    H = J(:, free)' * J(:, free);
    gf = g(free);
    improved = false;
    % Levenberg-Marquardt step on the free variables (Marquardt scaling by diag(H),
    % floored for a variable with no influence); the damping grows until the
    % projected step lowers the cost.
    for inner = 1 : 50
        dq = zeros(1, 4);
        dq(free) = -((H + mu * diag(max(diag(H), 1e-12))) \ gf)';
        qn = min(max(q + dq, lb), ub);
        [rn, Jn] = res_jac(qn);
        cn = sum(rn.^2);
        if cn < cost
            improved = true;
            break
        end
        mu = mu * 4;
        if mu > 1e20
            break
        end
    end
    if ~improved
        break
    end
    % Stop when the relative decrease of the cost or the relative step is at rounding level.
    step = max(abs(qn - q) ./ max(abs(q), 1));
    dc = (cost - cn) / max(cost, realmin);
    % Accept the step and relax the damping towards Gauss-Newton.
    q = qn; r = rn; J = Jn; cost = cn;
    mu = max(mu / 3, 1e-12);
    if dc < 1e-15 || step < 1e-14
        break
    end
end
fun = r;

    function [rr, JJ] = res_jac(p)
        % res_jac - Residuals of the model at p = [c, s, A, d] and their analytic
        % Jacobian (columns d/dc, d/ds, d/dA, d/dd; the derivatives in c and s
        % vanish on the flat side, where u = 0).
        % The half-Gaussian on its own side of the centre; on the other side of the centre it is flat at its peak
        % value (the model of one side only).
        c = p(1); ss = p(2); aa = p(3); dd = p(4);
        act = sgn * (t - c) > 0;
        u = zeros(size(t));
        u(act) = t(act) - c;
        E = exp(-0.5 * (u / ss).^2);
        rr = dd + aa * E - seg;
        JJ = [(aa * E .* u / ss^2)', (aa * E .* u.^2 / ss^3)', E', ones(numel(t), 1)];
    end
end
