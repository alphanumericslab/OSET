function best = fit_sigmoid(t, y, s_grid, side)
% fit_sigmoid - Best partial sigmoid on one limb of a wave, for
%   half_gaussian_bounds: y ~ d + A / (1 + exp(sgn (t - t0) / tau)), sgn +1
%   on the right (falling) limb, -1 on the left (rising) one.
%
%   t0 runs over the inner samples of t, tau over s_grid (both in samples, t
%   measured from the peak); A and d are the closed-form linear least
%   squares solution, all t0 at once.
%
% Syntax:
%   best = fit_sigmoid(t, y, s_grid, side)
%
% Inputs:
%   t: Time from the wave's peak (samples), vector of at least 3 samples.
%   y: The segment, vector of the length of t.
%   s_grid: Candidate time constants tau (samples), vector.
%   side: 'left' or 'right'.
%
% Outputs:
%   best: [t0, tau, A, d, mse], mse the mean squared residual of the best
%       fit (input units squared, >= 0).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

EXP_CLIP = 50; % unitless: exp overflow guard (the sigmoid is 0 or 1 beyond it)
if strcmp(side, 'right')
    sgn = 1.0;
else
    sgn = -1.0;
end
t = double(t(:)');
y = double(y(:)');
% For a fixed (t0, tau) the model is linear in A and d: A = cov(g, y) / var(g), d = mean(y) - A mean(g), and the
% mean squared residual is var(y) - cov(g, y)^2 / var(g).
ym = mean(y);
yv = var(y, 1);
best = [];
% Candidate inflection points: the inner samples of the limb.
t0s = t(2 : end - 1).';
for tau = s_grid(:)'
    % One row per candidate t0; the exponent is clipped against overflow (the sigmoid is 0 or 1 beyond it).
    g = 1.0 ./ (1.0 + exp(min(max(sgn * (t - t0s) / tau, -EXP_CLIP), EXP_CLIP)));
    gm = mean(g, 2);
    gv = var(g, 1, 2);
    cv = mean(g .* y, 2) - gm * ym;
    % A sigmoid that is constant over the limb fits no amplitude: its residual is set to infinity. The floor drops
    % such candidate kernels, not data points; the kernels lie in [0, 1], so 1e-12 is about 1e4 times the machine
    % epsilon of a unit-scale variance.
    ok = gv > 1e-12;
    gvs = gv; gvs(~ok) = 1.0; % 1.0: no division by a zero variance
    e = yv - cv.^2 ./ gvs; e(~ok) = inf;
    % Keep the best t0 of this tau if it beats the best so far.
    [~, j] = min(e);
    if isempty(best) || e(j) < best(5) % field 5 (the mean squared residual) of the vector below
        a = cv(j) / gv(j);
        best = [t0s(j), tau, a, ym - a * gm(j), max(e(j), 0.0)];
    end
end
end
