function [up_w, down_w, ok_up, ok_down] = half_widths(y, k, frac)
% half_widths - Widths (samples) before and after the peak k of y at a fraction frac of its height.
%
%   Used for the T-wave symmetry test of t_wave_morphology: on the rectified
%   dominant part of the wave, the trace is walked outwards from its peak on
%   each side until it is no longer above frac x y(k); the distances from the
%   peak to these crossings are the left (up-stroke) and right (down-stroke)
%   widths, whose ratio measures the symmetry. A side is found when the trace
%   falls to the level inside y (or its edge sample is at or below it);
%   otherwise the width runs to the edge of y and is flagged as not valid.
%
% Syntax:
%   [up_w, down_w, ok_up, ok_down] = half_widths(y, k)
%   [up_w, down_w, ok_up, ok_down] = half_widths(y, k, frac)
%
% Inputs:
%   y: Rectified wave (the dominant part made positive), vector
%   k: Index (1-based) of its peak
%   frac: Fraction of the peak height at which the widths are measured;
%       default 0.5 (half amplitude)
%
% Outputs:
%   up_w, down_w: Left and right widths (samples)
%   ok_up, ok_down: Logical, the left and right crossings were found
%
% Revision History:
%   2026: MATLAB port of the Python version (_half_widths of t_wave_morphology,
%         ecg-diagnosis project), kept in sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(frac)
    frac = 0.5;
end
L = numel(y);
% Level of the crossing; walk outwards from the peak until the trace is no longer above the level.
h = frac*y(k);
i = k;
while i > 1 && y(i) > h
    i = i - 1;
end
j = k;
while j < L && y(j) > h
    j = j + 1;
end
up_w = k - i;
down_w = j - k;
% A walk that stopped at an edge sample still above the level found no crossing on that side.
ok_up = i > 1 || y(1) <= h;
ok_down = j < L || y(L) <= h;
end
