function [s, amp, lev, e] = fit_half(t, y, s_grid, shape)
% fit_half - Best fit of y ~ d + A g(t; s) over the widths of a grid, for
%   half_gaussian_bounds; g the half-Gaussian exp(-t^2 / (2 s^2)) or the
%   half raised cosine (shape 'hann'), t measured from the centre (samples).
%
%   For each width the two coefficients are the closed-form least squares
%   solution (A = cov(g, y) / var(g), d = mean(y) - A mean(g)), all widths at
%   once; the residual is then var(y) - cov(g, y)^2 / var(g), and the width of
%   the smallest residual is returned. A width whose kernel is constant over
%   the segment fits only the level (A = 0).
%
% Syntax:
%   [s, amp, lev, e] = fit_half(t, y, s_grid, shape)
%
% Inputs:
%   t: Time from the centre (samples), vector.
%   y: The segment, vector of the length of t.
%   s_grid: Candidate widths (samples), vector.
%   shape: 'gauss' (default) or 'hann'.
%
% Outputs:
%   s: The best width (samples).
%   amp: Its amplitude A.
%   lev: Its level d.
%   e: Its mean squared residual (input units squared, >= 0).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it (fixes, help text and comments)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(shape)
    shape = 'gauss';
end
t = double(t(:)');
y = double(y(:)');
s_grid = double(s_grid(:));
% One row of the kernel per width of the grid.
G = kernel(t, s_grid, shape);
% Closed-form linear least squares of A and d per width, from the means,
% (population) variances and covariance of the kernel and the segment.
ym = mean(y);
yv = var(y, 1);
gm = mean(G, 2);
gv = var(G, 1, 2);
cv = mean(G .* y, 2) - gm * ym;
% A kernel whose variance over the segment is negligible against its squared mean is constant there: level only,
% residual var(y). The floor drops such candidate kernels, not data points; relative to the kernel's squared mean
% (at least 1), about 1e4 times the machine epsilon.
ok = gv > 1e-12 * max(1.0, max(gm.^2));
gvs = gv; gvs(~ok) = 1.0; % 1.0: no division by a zero variance
amp_all = cv ./ gvs; amp_all(~ok) = 0.0;
e_all = yv - cv.^2 ./ gvs; e_all(~ok) = yv;
% The width of the smallest residual; the clip removes a round-off negative.
[~, j] = min(e_all);
s = s_grid(j);
amp = amp_all(j);
lev = ym - amp_all(j) * gm(j);
e = max(e_all(j), 0.0);
end
