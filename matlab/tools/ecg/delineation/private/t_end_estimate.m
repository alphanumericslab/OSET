function e = t_end_estimate(rule, x, fs, last, end_, zt, pol, p)
% t_end_estimate - One T-end estimator on a curve, for the fused T end
%
%   rule: 'zhang' (the area indicator, given as zt), 'hg' (half-Gaussian, centre +
%   hg_k widths; Fattahi and Sameni 2022, p. 7), 'hann' (end of the fitted half raised
%   cosine's support), 'sigmoid' (partial sigmoid, t0 + 2 tau), 'tan_poly' (tangent of
%   a cubic fitted from the peak to zt, meeting the half-Gaussian's fitted level).
%
% Syntax:
%   e = t_end_estimate(rule, x, fs, last, end_, zt, pol, p)
%
% Inputs:
%   rule: 'zhang', 'hg', 'hann', 'sigmoid' or 'tan_poly'
%   x: Curve (vector)
%   fs: Sampling frequency (Hz)
%   last: The (last) T peak (1-based sample)
%   end_: End of the search (1-based sample)
%   zt: The area-indicator T end (1-based sample) or []
%   pol: Wave polarity (+1 or -1)
%   p: Parameter struct of ecg_delineate_avg_beat (hg_fit, hg_segment, hg_k)
%
% Outputs:
%   e: The T end (1-based fractional sample) or [] (no estimate)
%
% References:
%   Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram
%   parameter estimation. IEEE Trans Signal Process 2022;70:3181-3192 (p. 7: the
%   wave end as the Gaussian centre plus a multiple of its width).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

e = [];
% The area-indicator end is computed by the caller and passed through.
if strcmp(rule, 'zhang')
    e = zt;
    return
end
opts = struct('fit', p.hg_fit, 'segment', p.hg_segment);
switch rule
    case {'hg', 'hann', 'sigmoid'}
        % Model-based ends: a one-sided model fitted after the peak, its end read from the fitted parameters.
        shapes = struct('hg', 'gauss', 'hann', 'hann', 'sigmoid', 'sigmoid');
        opts.shape = shapes.(rule);
        hg = half_gaussian_bounds(x, fs, last, last, end_, opts, pol=pol, k=p.hg_k);
        if ~isempty(hg.offset) && ~isnan(hg.offset)
            e = hg.offset;
        end
    case 'tan_poly'
        % Tangent of a smooth cubic on the descending limb (peak to the area-indicator end), met with the
        % baseline level fitted by the half-Gaussian on that side.
        if isempty(zt)
            return
        end
        opts.shape = 'gauss';
        hg = half_gaussian_bounds(x, fs, last, last, end_, opts, pol=pol, k=p.hg_k);
        cv = model_curve(x, numel(x), poly=[last, zt, 3]);
        if isempty(cv)         % a limb too short for the cubic: no model tangent (not the noisy sample tangent)
            return
        end
        lv = hg.level_right;
        if isempty(lv) || ~isfinite(lv), lv = []; end     % a side not fitted (NaN level): no level
        tb = tangent_baseline_bound(x, fs, last, last, end_, pol=pol, side='right', level=lv, curve=cv);
        if ~isempty(tb) && ~isnan(tb)
            e = tb;
        end
    otherwise
        error('t_end_estimate:rule', 'unknown T-end estimator ''%s''', rule);
end
end
