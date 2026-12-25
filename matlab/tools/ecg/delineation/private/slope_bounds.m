function [on, off] = slope_bounds(c, a, pk, b, frac, w)
% slope_bounds - Onset and end of a wave on its slope curve
%
%   The onset and end of a wave peaking at pk on the slope curve c (the RMS over leads
%   of the signal's derivative): the last sample before the steepest point of the
%   upstroke (within w samples before pk, from a) and the first after the steepest
%   point of the downstroke (within w samples after pk, up to b) where c falls to frac
%   of that steepest slope. The slope curve does not depend on the reference level, so
%   a sloping PR segment or baseline is not part of the wave; the w limit keeps the
%   upstroke of the QRS (and the end of the T wave) out of the wave's own slopes. Both
%   bounds are [] when either side of the peak is shorter than two samples.
%
% Syntax:
%   [on, off] = slope_bounds(c, a, pk, b, frac, w)
%
% Inputs:
%   c: Slope curve (vector)
%   a, b: Search range (1-based samples)
%   pk: Peak of the wave (1-based sample)
%   frac: Fraction of the steepest slope (unitless)
%   w: Steepest-slope search half-width (samples)
%
% Outputs:
%   on, off: Onset and end (1-based samples), or [] when not found
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

on = [];
off = [];
if pk - a < 2 || b - pk < 2
    return
end
% Steepest upstroke and downstroke within w of the peak; the ranges end one sample short (Python's half-open
% slices), so both searches stay fewer than w samples from the peak and the upstroke search lo : pk - 1 leaves
% out the peak itself.
lo = max(a, pk - w);
hi = min(b, pk + w);
[~, k] = max(c(lo : pk - 1));
iu = lo + k - 1;
[~, k] = max(c(pk : hi - 1));
idn = pk + k - 1;
% Outward from the steepest points: the last low slope before the upstroke, the first after the downstroke.
left = find(c(a : iu - 1) <= frac * c(iu), 1, 'last');
right = find(c(idn : b) <= frac * c(idn), 1);
if ~isempty(left), on = a + left - 1; end
if ~isempty(right), off = idn + right - 1; end
end
