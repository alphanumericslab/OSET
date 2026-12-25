function lvl = piecewise_level(ref, caller)
% piecewise_level - A reference level as [v0, t0, slope], [] when the level is missing.
%
%   Private helper of the ECG wave measures (amplitude, area, peaks, points, QRS labels; Python
%   oset.ecg.features._piecewise.level). It normalizes the reference level against which a
%   wave is measured to one form, the line v0 + slope (t - t0): an empty ref is the signal's
%   zero ([0, 0, 0]), a number is a constant level ([v, 0, 0]), and three numbers
%   [v0, t0, slope] are the line of ecg_reference_level(kind="line") (t0 a 1-based sample
%   index), the line through the signal at two isoelectric points. A NaN anywhere
%   marks a level that could not be measured; the caller then returns NaN for the measure.
%
% Syntax:
%   lvl = piecewise_level(ref, caller)
%
% Inputs:
%   ref: [], a number, or [v0, t0, slope]; NaN = missing.
%   caller: Name of the calling function, for the error identifier <caller>:ref.
%
% Outputs:
%   lvl: 1 x 3 [v0, t0, slope], or [] when the level is missing (NaN).
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/levels.py.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% No reference: the signal's zero
if isempty(ref)
    lvl = [0, 0, 0];
    return
end
r = double(ref(:)).';
% One number: a constant level (slope 0, t0 irrelevant).
if isscalar(r)
    if isnan(r)
        lvl = [];
    else
        lvl = [r, 0, 0];
    end
    return
end
% Otherwise a line [v0, t0, slope]; NaN in any term means a missing level
if numel(r) ~= 3
    error([caller ':ref'], 'ref must be None, a number or (v0, t0, slope)');
end
if any(isnan(r))
    lvl = [];
else
    lvl = r;
end
end
