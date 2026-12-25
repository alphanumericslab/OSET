function out = piecewise_breakpoints(t0, t1)
% piecewise_breakpoints - The knots of the piecewise-linear signal on [t0, t1].
%
%   Private helper of the ECG wave measures (Python oset.ecg.features._piecewise.breakpoints):
%   t0, every whole sample index strictly between, t1.
%
% Syntax:
%   out = piecewise_breakpoints(t0, t1)
%
% Inputs:
%   t0, t1: Fractional sample indexes, t0 <= t1.
%
% Outputs:
%   out: Row vector of the knots; a zero-length window has the single knot t0.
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

k = floor(t0) + 1; % first whole sample index after t0
mid = k : ceil(t1) - 1;
mid = mid(mid < t1);
out = [t0, mid];
if t1 > t0
    out(end + 1) = t1; % a zero-length window has the single knot t0
end
end
