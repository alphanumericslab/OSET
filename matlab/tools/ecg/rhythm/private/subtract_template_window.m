function res = subtract_template_window(res, x, tpl, s, lo, hi, scale_range, tw, base, min_window)
% subtract_template_window - Subtract a scaled, tapered template (minus its chord) from a window of the signal.
%
%   One step of the QRS-T cancellation of qrst_cancel_template (_sub of the
%   Python version). Within the window, the chord (the straight line joining
%   the first and last samples) is removed from both the beat and the
%   template, so that baseline offset and drift enter neither the fit nor
%   the subtraction. Each lead's template is then scaled by its least-squares
%   fit to the beat, clipped to scale_range so that a noisy beat cannot
%   inflate or cancel the template, and subtracted after a raised-cosine
%   taper of tw samples at both ends, which avoids steps at the window edges
%   of the residual.
%
% Syntax:
%   res = subtract_template_window(res, x, tpl, s, lo, hi, scale_range, tw, base, min_window)
%
% Inputs:
%   res: channels x samples, the residual being built.
%   x: channels x samples, the signal the scale is fitted to.
%   tpl: channels x L template whose first sample lies at sample s (1-based).
%   s: sample of the template's first column.
%   lo, hi: window, samples lo to hi - 1 (1-based, end exclusive; hi is cut to the
%       template's end).
%   scale_range: [min max] of the per-lead least-squares scale factor.
%   tw: raised-cosine taper length (samples).
%   base: [] to subtract from x, else the signal subtracted from (e.g. res).
%   min_window: windows shorter than this (samples) are left unchanged.
%
% Outputs:
%   res: res with res(:, lo:hi-1) = base - taper.*scale.*(template minus its chord).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, R90)
%   2026: Re-synced to the reviewed Python version (fixes, help text and comments)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c0 = max(lo - s, 0); c1 = min(hi - s, size(tpl, 2));      % numpy slice tpl[:, lo - s:hi - s]
t = tpl(:, c0 + 1 : c1);
hi = lo + size(t, 2);
% The template may end before hi; a part shorter than min_window is left as it is.
m = hi - lo;
if m < min_window
    return
end
% Remove from the beat and the template the chord joining their first and last samples, so that the baseline
% offset and drift of the window enter neither the fit nor the subtraction.
ramp = (0 : m - 1)/max(m - 1, 1); % guards m - 1 = 0 if MIN_WINDOW_SAMPLES drops below 2
seg = x(:, lo : hi - 1);
segc = seg - (seg(:, 1) + (seg(:, end) - seg(:, 1)).*ramp);
tc = t - (t(:, 1) + (t(:, end) - t(:, 1)).*ramp);
% Least-squares scale per lead (1 for a flat template lead), clipped to scale_range.
den = sum(tc.*tc, 2);
num = sum(segc.*tc, 2);
sc = ones(size(den));
sc(den > 0) = num(den > 0)./den(den > 0);
nan_sc = isnan(sc);
sc = min(max(sc, scale_range(1)), scale_range(2));
sc(nan_sc) = NaN;                                          % np.clip keeps NaN
% Subtract from x, or from base when a part is subtracted from an already partly cancelled residual.
if isempty(base)
    src = x;
else
    src = base;
end
res(:, lo : hi - 1) = src(:, lo : hi - 1) - taper(m, tw).*sc.*tc;
end
