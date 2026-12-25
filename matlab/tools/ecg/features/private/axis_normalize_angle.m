function a = axis_normalize_angle(angle, low, include_low)
% axis_normalize_angle - An angle (deg) brought into a 360-degree range.
%
%   Private helper of ecg_axis_angle and ecg_frontal_axis (Python
%   oset.ecg.features.ecg_axis_angle._normalize_angle): the angle in (low, low + 360], or in
%   [low, low + 360) with include_low = true. The angle is wrapped by a modulo 360 of its
%   offset from low; with the default (low = -180, include_low = false) the result is in
%   (-180, 180], the usual range of the frontal QRS axis, so that -180 is reported as +180.
%
% Syntax:
%   a = axis_normalize_angle(angle)
%   a = axis_normalize_angle(angle, low, include_low)
%
% Inputs:
%   angle: Angle in degrees (scalar).
%   low: Lower end (deg) of the range. Default -180.
%   include_low: False: (low, low + 360]; true: [low, low + 360). Default false.
%
% Outputs:
%   a: The angle in the range (deg).
%
% Example:
%   axis_normalize_angle(270)          % -90 (a superior axis)
%   axis_normalize_angle(-30, 0, true) % 330
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/axis.py.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2
    low = -180;
end
if nargin < 3
    include_low = false;
end
a = mod(angle - low, 360); % mod has the sign of the divisor, as Python's %
% In the half-open range (low, low + 360] the angle low itself is written low + 360.
if ~include_low && a == 0
    a = 360;
end
a = a + low;
end
