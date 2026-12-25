function te = t_end_fused(x, fs, last, end_, zt, pol, p, drop_past_end)
% t_end_fused - Fused T end: the median of the T-end estimators that give a value.
%
%   The median of the estimators p.t_end_fusion that give a value (Li et al. 2026,
%   p. 4: the QT as the median of independent estimators), clipped to [last + 1, end_]
%   and rounded (half to even). [] (not delineated) when the area indicator finds no
%   end in the search range (zt empty): the wave runs past the window, and a model
%   fitted to its truncated limb would only be clipped to the window's end. With
%   drop_past_end (the lead T ends), an estimate at or beyond end_ gives no value:
%   clipped to end_, it would pin the lead's point at the window's edge, where the
%   latest-lead rule could take it. The global T end keeps the clipped estimates
%   (dropping them would lose the T wave of fast rhythms whose window ends at the
%   next beat, e.g. 2:1 atrial flutter). The estimators are those of
%   ecg_delineate_avg_beat (t_end_estimate): by default the Zhang area indicator,
%   the end of a half raised cosine fitted after the T peak and the tangent of a
%   cubic fitted on the descending limb.
%
% Syntax:
%   te = t_end_fused(x, fs, last, end_, zt, pol, p)
%   te = t_end_fused(x, fs, last, end_, zt, pol, p, drop_past_end)
%
% Inputs:
%   x: Curve (vector)
%   fs: Sampling frequency (Hz)
%   last: The (last) T peak (1-based sample)
%   end_: End of the search (1-based sample)
%   zt: The area-indicator T end (1-based sample) or []
%   pol: Wave polarity (+1 or -1)
%   p: Parameter struct of ecg_delineate_avg_beat
%   drop_past_end: Drop the estimates at or past end_ (default false)
%
% Outputs:
%   te: The T end (1-based sample) or []
%
% References:
%   Li Q, Barnett K, Xue J, Albert DE, Deepanshi, Bahrami Rad A, Sameni R, Clifford GD.
%   Fusion-based QT interval estimation for enhanced long QT detection on a South
%   African population using mobile ECG. Physiol Meas 2026;47:025011.
%   doi:10.1088/1361-6579/ae3fe4 (p. 4: the QT as the median of independent estimators)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 8 || isempty(drop_past_end), drop_past_end = false; end
te = [];
% No area-indicator end in range: the wave runs past the window (not delineated)
if isempty(zt)
    return
end
% Collect the estimates that exist (and, with drop_past_end, lie before end_)
rules = cellstr(p.t_end_fusion);
v = [];
for i = 1 : numel(rules)
    e = t_end_estimate(rules{i}, x, fs, last, end_, zt, pol, p);
    if ~isempty(e) && ~(drop_past_end && e >= end_)
        v(end + 1) = e; %#ok<AGROW>
    end
end
if isempty(v)
    return
end
% Median clipped to [last + 1, end_], rounded half to even on the 0-based index (numpy, for parity with Python)
q = min(end_, max(last + 1, median(v))) - 1;
r = round(q);
if abs(q - fix(q)) == 0.5
    r = 2 * round(q / 2);
end
te = r + 1;
end
