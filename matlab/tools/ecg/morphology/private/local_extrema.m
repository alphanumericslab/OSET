function [maxima, minima] = local_extrema(y)
% local_extrema - Indices of the strict local maxima and minima of y.
%
%   Flat runs are skipped by working on the non-zero differences only, so a plateau that is a
%   maximum or a minimum is reported once, at its middle (the lower middle for an even length).
%   The first and last samples are never extrema (no difference on their outer side). Used by
%   wave_notches (notches of a rectified wave, dips of the slope magnitude), st_segment_shape
%   (the trough of a saddle-back ST segment), terminal_qrs_notch_slur and epsilon_wave_detect.
%
% Syntax:
%   [maxima, minima] = local_extrema(y)
%
% Inputs:
%   y: signal vector (any orientation)
%
% Outputs:
%   maxima, minima: 1-based indices into y, row vectors
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, _morphology_common.local_extrema)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

d = diff(double(y(:)).');
nz = find(d ~= 0);
maxima = zeros(1, 0);
minima = zeros(1, 0);
% Consecutive non-zero differences of opposite sign bracket an extremum; between them lies a flat
% run (if any).
for q = 1 : numel(nz) - 1
    a = nz(q);
    b = nz(q + 1);
    if d(a) > 0 && d(b) < 0
        maxima(end + 1) = floor((a + b - 1)/2) + 1; %#ok<AGROW> middle of the plateau y(a + 1 .. b)
    elseif d(a) < 0 && d(b) > 0
        minima(end + 1) = floor((a + b - 1)/2) + 1; %#ok<AGROW> middle of the plateau y(a + 1 .. b)
    end
end
end
