function m = piecewise_missing(x)
% piecewise_missing - True for a point or value that is not measured: [] or NaN.
%
%   Private helper of the ECG wave measures (Python oset.ecg.features._piecewise.missing).
%   An onset, offset or level that was not delineated or not measured is passed as [] (Python
%   None) or NaN; the measures return NaN for it rather than guess a value. A non-numeric
%   input or more than one number raises piecewise_missing:type, so that a vector passed by
%   mistake is not silently read as missing or present.
%
% Syntax:
%   m = piecewise_missing(x)
%
% Inputs:
%   x: A number, NaN or [].
%
% Outputs:
%   m: Logical scalar, true for [] or NaN.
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

if isempty(x)
    m = true;
    return
end
% Only a single number is a valid point or value
if ~(isnumeric(x) || islogical(x)) || ~isscalar(x)
    error('piecewise_missing:type', 'a number, NaN or None is expected, got %s', class(x));
end
m = isnan(double(x));
end
