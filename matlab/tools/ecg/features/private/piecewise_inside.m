function tf = piecewise_inside(x, t)
% piecewise_inside - True when the fractional sample index t lies on the signal.
%
%   Private helper of the ECG wave measures (Python oset.ecg.features._piecewise.inside).
%   Between samples the lead is read as a straight line, so a fractional index
%   can be measured whenever it lies between the first and the last sample.
%
% Syntax:
%   tf = piecewise_inside(x, t)
%
% Inputs:
%   x: The lead, a vector.
%   t: Fractional 1-based sample index.
%
% Outputs:
%   tf: True when 1 <= t <= numel(x).
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/_signal.py.
%
% Revision History:
%   2026: First release (ecg-diagnosis project); MATLAB port of the Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tf = 1 <= t && t <= numel(x);
end
