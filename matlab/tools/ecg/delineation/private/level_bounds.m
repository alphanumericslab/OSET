function [on, off] = level_bounds(c, a, pk, b, frac)
% level_bounds - Onset and end of a hump by a level fraction of its height above
%   each side's minimum
%
%   The hump of curve c peaks at pk: the onset is the last sample before pk (from a)
%   and the end the first after it (up to b) where c is at most its lowest value on
%   that side plus frac (unitless) of the hump above it. Each side has its own floor,
%   so a baseline at different levels before and after the wave does not shift the
%   other bound. Used on sign-free curves (the RMS over leads or |x|) of
%   the average beat, where the wave is a single hump above its baseline.
%
% Syntax:
%   [on, off] = level_bounds(c, a, pk, b, frac)
%
% Inputs:
%   c: Curve (vector)
%   a, b: Search range (1-based samples)
%   pk: Peak of the hump (1-based sample)
%   frac: Level fraction of the hump (unitless)
%
% Outputs:
%   on, off: Onset and end (1-based samples), or [] when not found
%
% Revision History:
%   2026: First release (ecg-diagnosis project, R90); MATLAB port of the
%       Python version (ecg_delineate_avg_beat._level_bounds), moved to OSET
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Each side's floor and threshold: frac of the hump's height above that side's own minimum.
lo_l = min(c(a : pk));
lo_r = min(c(pk : b));
th_l = lo_l + frac * (c(pk) - lo_l);
th_r = lo_r + frac * (c(pk) - lo_r);
% Onset: the last low sample before the peak; end: the first low sample from the peak on.
left = find(c(a : pk - 1) <= th_l, 1, 'last');
right = find(c(pk : b) <= th_r, 1);
on = [];
off = [];
if ~isempty(left), on = a + left - 1; end
if ~isempty(right), off = pk + right - 1; end
end
