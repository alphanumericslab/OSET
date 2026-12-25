function [ok, t0, t1] = piecewise_window(x, start, stop)
% piecewise_window - The bounds of a usable window [start, stop] on the signal.
%
%   Private helper of the ECG wave measures (Python oset.ecg.features._piecewise.window).
%   A missing bound, a bound outside the signal or a reversed window is not usable; a
%   zero-length window (t0 == t1) is.
%
% Syntax:
%   [ok, t0, t1] = piecewise_window(x, start, stop)
%
% Inputs:
%   x: The lead, a row vector.
%   start, stop: Fractional 1-based sample indexes; NaN or [] = missing.
%
% Outputs:
%   ok: True for a usable window.
%   t0, t1: The bounds (NaN when not usable).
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

ok = false;
t0 = NaN;
t1 = NaN;
if piecewise_missing(start) || piecewise_missing(stop)
    return
end
a = double(start);
b = double(stop);
% Both bounds on the signal and in time order; a zero-length window (t0 == t1) is usable.
if ~(piecewise_inside(x, a) && piecewise_inside(x, b)) || b < a
    return
end
ok = true;
t0 = a;
t1 = b;
end
