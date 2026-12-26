function out = model_curve(x, n, opts)
% model_curve - A smooth model of one side of a wave on the n samples of
%   its curve, NaN outside the fitted part, for the curve input of
%   tangent_baseline_bound.
%
%   The model is on the sample axis 1..n.
%
%   With hg, the fitted half-Gaussian (or half raised cosine, or partial
%   sigmoid) of half_gaussian_bounds on the given side: level + amp g(t - c)
%   on its own side of the center c, flat at its peak on the other side; its
%   steepest point is its inflection point (c +/- s for the Gaussian). With
%   poly, a polynomial of that order fitted by least squares on the wave's
%   descending or rising limb x(a:b) (order 3 is the lowest with an
%   inflection point), evaluated on a..b. A smooth model is used because the
%   derivative of the recorded beat is noisy, and the tangent at its steepest
%   sample is too steep. Sample indices are 1-based; the model is NaN where
%   it is not defined.
%
% Syntax:
%   out = model_curve(x, n, hg=hg, side=side)
%   out = model_curve(x, n, poly=[a, b, order])
%
% Inputs:
%   x: The curve, vector (any unit; used by poly only; [] otherwise).
%   n: Length of the sample axis (samples).
%   Name-Value options:
%   hg: The output struct of half_gaussian_bounds (its c_<side>, s_<side>,
%       amp_<side>, level_<side> and shape); [] for none.
%   side: The side of hg to model, 'right' (default) or 'left'.
%   poly: [a, b, order]: 1-based first and last sample of the limb and the
%       polynomial order (used without hg); [] for none.
%
% Outputs:
%   out: Row vector of n samples (units of x, or of the amp and level of hg),
%       NaN outside the fitted part; [] when the
%       side of hg is not fitted (a NaN or missing center or amplitude, or a
%       zero amplitude), when the polynomial's segment has fewer than
%       order + 3 samples (b - a < order + 2 after clipping), or when
%       neither hg nor poly is given.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with it
%   2026 (v5.1.0): help: the first line no longer names the sample axis (the folder README
%       showed the Python axis 0..n-1 for this function)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    n (1,1) double
    opts.hg = []
    opts.side {mustBeTextScalar} = 'right'
    opts.poly = []
end
hg = opts.hg;
side = char(opts.side);
poly = opts.poly;
EXP_CLIP = 50; % unitless: exp overflow guard (the sigmoid is 0 or 1 beyond it)
n = fix(double(n));
out = nan(1, n);
right = strcmp(side, 'right');
% The fitted half-wave model of half_gaussian_bounds.
if ~isempty(hg)
    cf = ['c_' side]; af = ['amp_' side];
    if ~is_set(hg, cf) || ~is_set(hg, af) || hg.(af) == 0
        out = []; % the side is not fitted (NaN fit fields)
        return
    end
    c = hg.(cf); s_ = hg.(['s_' side]); amp = hg.(af); lev = hg.(['level_' side]);
    t = 1 : n;
    shape = 'gauss';
    if isfield(hg, 'shape')
        shape = hg.shape;
    end
    % Partial sigmoid: falling after its inflection c on the right limb, rising before it on the left one;
    % the exponent is clipped against overflow (the sigmoid is 0 or 1 beyond the clip).
    if strcmp(shape, 'sigmoid')
        if right, sgn = 1.0; else, sgn = -1.0; end
        out(:) = lev + amp ./ (1.0 + exp(min(max(sgn * (t - c) / s_, -EXP_CLIP), EXP_CLIP)));
        return
    end
    % Half-Gaussian or half raised cosine on its own side of the center; on the other side t - c is set to 0, so
    % the model stays flat at its peak (a model of one side only).
    if right, sgn = 1; else, sgn = -1; end
    u = zeros(1, n);
    act = (t - c) * sgn > 0;
    u(act) = t(act) - c;
    out(:) = lev + amp * kernel(u, s_, shape);
    return
end
% A polynomial fitted on the limb x(a:b), evaluated on the limb only.
if ~isempty(poly)
    x = double(x(:)');
    poly = double(poly); a = fix(poly(1)); b = fix(poly(2)); order = fix(poly(3));
    a = max(1, a); b = min(numel(x), b);
    % Too few samples for the fit: no model (no fallback to the recorded samples). A polynomial of order k has
    % k + 1 coefficients and k + 1 samples fit it exactly; k + 3 leave two residual degrees of freedom.
    if b - a < order + 2
        out = [];
        return
    end
    % The axis starts at 0 on the limb's first sample, to keep the powers of t small.
    t = a : b;
    cf = polyfit(t - a, x(a : b), order);
    out(a : b) = polyval(cf, t - a);
    return
end
out = [];
end

function tf = is_set(s, f)
% A field present, non-empty and finite.
tf = isfield(s, f) && isscalar(s.(f)) && isnumeric(s.(f)) && isfinite(s.(f));
end
