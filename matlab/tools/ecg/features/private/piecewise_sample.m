function v = piecewise_sample(x, t)
% piecewise_sample - The signal at a fractional sample index, by linear interpolation.
%
%   Private helper of the ECG wave measures (Python oset.ecg.features._piecewise.sample).
%   The signal is a straight line between samples: with i = floor(t), the value is
%   x(i) + (x(i+1) - x(i)) (t - i). A whole index returns the stored sample itself (no
%   rounding error), and t = numel(x) returns the last sample. t must lie on the signal
%   (the callers check it with piecewise_inside).
%
% Syntax:
%   v = piecewise_sample(x, t)
%
% Inputs:
%   x: The lead, a row vector.
%   t: Fractional 1-based sample index, 1 <= t <= numel(x).
%
% Outputs:
%   v: The interpolated value.
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/_signal.py.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

i = floor(t);
n = numel(x);
% At the last sample there is no right neighbour to interpolate with.
if i >= n
    v = x(n);
    return
end
% Linear interpolation between the two neighbouring samples.
frac = t - i;
if frac == 0
    v = x(i); % on a whole sample: the stored value itself
    return
end
a = x(i);
b = x(i + 1);
v = a + (b - a) * frac;
end
