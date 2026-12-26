function out = half_gaussian_bounds(x, fs, peak, a, b, params, opts)
% half_gaussian_bounds - Onset and offset of an ECG wave from two
%   half-Gaussians fitted by least squares, one on either side of the wave's
%   peak.
%
%   Each side of the wave is modeled as d + A exp(-(t - c)^2 / (2 s^2)) with
%   its center c fixed at the wave's peak and its own amplitude A, width s and
%   baseline d (so a wave whose preceding and following levels differ, e.g. a
%   P wave over a PR segment that is not at the TP level, keeps both levels).
%   For each candidate width s the model is linear in A and d, which are
%   solved exactly by least squares; s is chosen by the smallest residual over
%   a grid of widths. The onset is c - k s_left and the offset c + k s_right
%   (Fattahi and Sameni 2022, p. 7: onsets and offsets at the Gaussian model's
%   center minus and plus beta times its width, beta = 3, where the Gaussian
%   has fallen to 1.1 % of its peak). Waves are often asymmetric, so the two
%   sides have their own widths.
%
%   Two other shapes can replace the half-Gaussian (params.shape): the half
%   raised cosine, a model of finite support whose fitted support ends where
%   the wave reaches its level, so no multiplier is needed; and the partial
%   sigmoid, whose inflection point is free and whose tangent there meets the
%   fitted level at t0 +/- 2 tau. params.fit = 'nls' refines the grid fit of
%   the half-Gaussian by bounded nonlinear least squares over the center,
%   width, amplitude and level. Sample indices are 1-based (fractional for
%   the boundaries); a boundary that is not found is NaN, and so is a fit
%   field that is not fitted.
%
% Syntax:
%   out = half_gaussian_bounds(x, fs, peak, a, b)
%   out = half_gaussian_bounds(x, fs, peak, a, b, params)
%   out = half_gaussian_bounds(..., Name=Value)
%
% Inputs:
%   x: One curve (a lead in uV, or the RMS curve over leads) on the
%       average-beat axis, vector (any orientation).
%   fs: Sampling frequency (Hz).
%   peak: Sample of the wave's peak (1-based), the center of both halves.
%   a, b: The search range (1-based samples, clipped into the curve): the
%       left half is fitted on [a, peak], the right half on [peak, b].
%   params (optional): Struct of overrides of the defaults ([] for none),
%       all its options:
%       fit: 'grid' (default: center at the given peak, width on a grid,
%           amplitude and level by linear least squares) or 'nls' (center,
%           width, amplitude and level by bounded nonlinear least squares,
%           started from the grid fit; half-Gaussian of the wave's polarity
%           only).
%       segment: 'range' (default: each half fitted over the whole given
%           range) or 'to_minimum' (the right half ends at the curve's
%           minimum after the peak, the left half starts at the minimum
%           before it, where the wave's descent ends and the neighboring
%           wave or baseline begins).
%       s_min_ms, s_max_ms: The width grid, from 2 ms to 200 ms (a half-wave
%           of 3 x 200 = 600 ms covers any T wave).
%       s_steps: Count of the geometric width grid. Default 120.
%       shape: 'gauss' (default: the half-Gaussian, boundary at k widths),
%           'sigmoid' (a partial sigmoid on each limb,
%           d + A / (1 + exp(+/-(t - t0) / tau)), its inflection t0 free:
%           boundary where the tangent at the inflection meets the fitted
%           level, t0 +/- 2 tau, no k) or 'hann' (a half raised cosine,
%           d + A (1 + cos(pi t / s)) / 2 for |t| < s, d beyond: a model of
%           finite support that reaches its level, so the fitted support s
%           is the boundary and no k is needed).
%       hann_s_max_factor: The 'hann' widths are searched up to this
%           x s_max_ms (unitless; default 3, the support of the widest
%           Gaussian at k = 3).
%       min_side_samples: Count: a side with fewer samples is not fitted.
%           Default 4.
%       sigmoid_steps: Count of the geometric grid of tau of the 'sigmoid'
%           shape (s_min_ms / 2 to s_max_ms / 2). Default 40.
%       nls_centre_frac: The 'nls' fit's center stays within +/- this
%           fraction of the side's length (unitless). Default 0.25.
%   Name-Value options:
%   pol: The wave's polarity, +1 (an upward wave or an RMS curve, default)
%       or -1.
%   k: Width multiplier of the boundary (beta of Fattahi and Sameni 2022,
%       p. 7; default 3), or 'noise': per side, the multiplier at which the
%       fitted half-Gaussian falls to the fit's residual RMS,
%       sqrt(2 ln(A / rmse)) (no fixed number).
%
% Outputs:
%   out: Struct with a fixed set of fields:
%       onset, offset: The boundaries (1-based fractional sample indexes),
%           or NaN.
%       shape: The model used.
%       c_left, c_right: The centers (1-based samples).
%       s_left, s_right: The widths (samples); s_left_ms, s_right_ms (ms).
%       amp_left, amp_right, level_left, level_right: Amplitudes and levels
%           (units of x, with the wave's polarity).
%       rmse_left, rmse_right: RMS residuals of the fits (units of x).
%       k_left, k_right: The multipliers found with k = 'noise'; NaN
%           otherwise.
%       A side whose segment has fewer than min_side_samples samples is not
%       fitted: its fit fields are NaN and its onset (left) or offset
%       (right) is NaN. A side whose fitted amplitude does not have the
%       wave's polarity has its fit fields filled and only its onset or
%       offset set to NaN (so does a side whose fitted amplitude does not
%       exceed the residual RMS with k 'noise', whose k_<side> is then NaN).
%
% References:
%   D. Fattahi, R. Sameni, Cramer-Rao lower bounds of model-based
%   electrocardiogram parameter estimation, IEEE Trans Signal Process
%   2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it (fixes, help text and comments)
%   2026 (v5.1.0): the integer part of sigmoid_steps is used, as for s_steps
%         (the Python argument order now follows this function's)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    peak (1,1) double
    a (1,1) double
    b (1,1) double
    params = []
    opts.pol (1,1) double = 1
    opts.k = 3.0
end
pol = opts.pol;
k = opts.k;
if isempty(params)
    params = struct();
end
p = struct('fit', 'grid', 'segment', 'range', 's_min_ms', 2.0, 's_max_ms', 200.0, 's_steps', 120, ...
    'shape', 'gauss', 'hann_s_max_factor', 3.0, 'min_side_samples', 4, 'sigmoid_steps', 40, ...
    'nls_centre_frac', 0.25);
fn = fieldnames(params);
for i = 1 : numel(fn)
    p.(fn{i}) = params.(fn{i});
end
% Work on an upright wave: a negative wave is flipped, and its amplitudes and levels are flipped back in the output.
if pol >= 0
    sg = 1.0;
else
    sg = -1.0;
end
x = double(x(:)') * sg;
n = numel(x);
peak = fix(double(peak)); a = max(1, fix(double(a))); b = min(n, fix(double(b)));
shape = p.shape;
% Geometric grid of widths, ms converted to samples; the 'hann' support is searched up to the support of the
% widest Gaussian at k = 3.
s_hi = p.s_max_ms;
if strcmp(shape, 'hann')
    s_hi = s_hi * p.hann_s_max_factor;
end
s_grid = np_geomspace(p.s_min_ms, s_hi, fix(p.s_steps)) * fs / 1000.0;
noise = ischar(k) || isstring(k);
% A fixed set of fields: every fit field is NaN until its side is fitted.
out = struct('onset', NaN, 'offset', NaN, 'shape', shape);
sides = {'left', 'right'};
for i = 1 : 2
    out.(['c_' sides{i}]) = NaN; out.(['s_' sides{i}]) = NaN; out.(['s_' sides{i} '_ms']) = NaN;
    out.(['amp_' sides{i}]) = NaN; out.(['level_' sides{i}]) = NaN; out.(['rmse_' sides{i}]) = NaN;
    out.(['k_' sides{i}]) = NaN;
end
% The two halves share the peak sample: the left one is fitted on [a, peak], the right one on [peak, b].
for i = 1 : 2
    side = sides{i};
    if i == 1
        lo = a; hi = peak;
    else
        lo = peak; hi = b;
    end
    % 'to_minimum': the half ends at the curve's minimum on its side, where the wave's descent ends and the
    % neighboring wave or baseline begins.
    if strcmp(p.segment, 'to_minimum') && hi - lo + 1 >= p.min_side_samples
        [~, j] = min(x(lo : hi));
        if i == 2
            hi = lo + j - 1;
        else
            lo = lo + j - 1;
        end
    end
    % Too short a side is not fitted: its fields stay NaN and its boundary NaN.
    if hi - lo + 1 < p.min_side_samples
        continue
    end
    % Time from the peak (samples), the model's center.
    t = (lo : hi) - peak;
    seg = x(lo : hi);
    % Partial sigmoid: tau on its own geometric grid, half the range of the widths.
    if strcmp(shape, 'sigmoid')
        sgs = np_geomspace(p.s_min_ms / 2.0, p.s_max_ms / 2.0, fix(p.sigmoid_steps)) * fs / 1000.0;
        best = fit_sigmoid(t, seg, sgs, side);
        t0 = best(1); tau = best(2); amp = best(3); lev = best(4); e = best(5);
        out.(['c_' side]) = peak + t0; out.(['s_' side]) = tau; out.(['s_' side '_ms']) = tau * 1000.0 / fs;
        out.(['amp_' side]) = amp * sg; out.(['level_' side]) = lev * sg; out.(['rmse_' side]) = sqrt(e);
        % A fitted amplitude of the wave's polarity gives the boundary; otherwise the side has no boundary.
        if amp > 0
            if i == 2
                out.offset = peak + t0 + 2.0 * tau; % t0 + 2 tau, the tangent at the inflection meets the level
            else
                out.onset = peak + t0 - 2.0 * tau;
            end
        end
        continue
    end
    % Grid fit with the center at the peak; the 'nls' option refines it from there (half-Gaussian of the wave's
    % polarity only).
    [s, amp, lev, e] = fit_half(t, seg, s_grid, shape);
    c_shift = 0.0;
    if strcmp(p.fit, 'nls') && amp > 0 && strcmp(shape, 'gauss')
        if i == 2
            sgn = 1.0;
        else
            sgn = -1.0;
        end
        % Bounds: the center within +/- nls_centre_frac of the side's length from the peak, the width within the
        % grid, a non-negative amplitude (the wave's polarity), a free level; the start is moved just inside them
        % (the trust-region solver needs a start strictly inside the bounds; 1e-9 in the parameters' units,
        % samples or uV, changes no fit).
        w = hi - lo + 1;
        q0 = [0.0, s, amp, lev];
        lb = [-w * p.nls_centre_frac, s_grid(1), 0.0, -inf];
        ub = [w * p.nls_centre_frac, s_grid(end), inf, inf];
        for m = 1 : 4
            if isfinite(lb(m)) || isfinite(ub(m))
                q0(m) = min(max(q0(m), lb(m) + 1e-9), ub(m) - 1e-9);
            end
        end
        [q, fun] = nls_half_gauss(t, seg, sgn, q0, lb, ub);
        c_shift = q(1); s = q(2); amp = q(3); lev = q(4);
        % Mean squared residual of the nonlinear fit, as the grid fit returns it.
        e = mean(fun.^2);
    end
    out.(['c_' side]) = peak + c_shift; out.(['s_' side]) = s; out.(['s_' side '_ms']) = s * 1000.0 / fs;
    out.(['amp_' side]) = amp * sg; out.(['level_' side]) = lev * sg; out.(['rmse_' side]) = sqrt(e);
    % A fitted amplitude against the wave's polarity: the fit fields stand, the side has no boundary.
    if amp <= 0
        continue
    end
    % The multiplier of the width: k as given (beta = 3 of Fattahi and Sameni 2022, p. 7, by default).
    kk = k;
    if strcmp(shape, 'hann')
        % The support's end; with k 'noise', where the fitted wave falls to the fit's residual:
        % A (1 + cos(pi k)) / 2 = rmse, k = acos(2 rmse / A - 1) / pi; not found when A <= rmse.
        kk = 1.0;
        if noise
            rm = sqrt(e);
            if rm <= 0 || amp <= rm % a zero residual gives no noise level
                continue
            end
            kk = acos(2.0 * rm / amp - 1.0) / pi;
            out.(['k_' side]) = kk;
        end
    elseif noise
        % The boundary where the fitted wave falls to the fit's residual level (it can no longer be told from the
        % model error): A exp(-k^2 / 2) = rmse, k = sqrt(2 ln(A / rmse)); not found when A <= rmse.
        rm = sqrt(e);
        if rm <= 0 || amp <= rm % a zero residual gives no noise level (log of A / 0)
            continue
        end
        kk = sqrt(2.0 * log(amp / rm));
        out.(['k_' side]) = kk;
    end
    % The boundary is kk widths from the (possibly refined) center.
    if i == 1
        out.onset = peak + c_shift - kk * s;
    else
        out.offset = peak + c_shift + kk * s;
    end
end
end
