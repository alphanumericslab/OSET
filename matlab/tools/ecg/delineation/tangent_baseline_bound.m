function t_cross = tangent_baseline_bound(x, fs, peak, a, b, opts)
% tangent_baseline_bound - The boundary of a wave on one side of its peak,
%   as the intersection of the tangent at the steepest point of the wave's
%   slope on that side with the baseline (the tangent method).
%
%   The AHA/ACCF/HRS recommendations, part IV, p. 5: 'the downslope of the T
%   wave ... extended by drawing a tangent to the steepest proportion of the
%   downslope until it crosses the TP segment'. For a Gaussian wave and its
%   fitted level the intersection lies two widths from its centre, whatever
%   its amplitude. With curve (a smooth model of the wave on the same sample
%   axis, model_curve) the steepest point and tangent are those of the
%   model: the derivative of the recorded beat is noisy, and its steepest
%   sample gives too steep a tangent, which meets the baseline early. The
%   baseline is a constant level or a straight line (segment_line) on the
%   sample axis; the boundary is a fractional 1-based sample index.
%
%   With s = x (or curve when given), the steepest point i of the
%   gradient of s on the chosen side, slope its gradient there, and the
%   baseline m t + c, the boundary is the solution of
%   s(i) + slope (t - i) = m t + c, i.e. t = (c - s(i) + slope i) / (slope - m). This is the tangent method of the
%   AHA/ACCF/HRS recommendations for the T-wave end, applied here to the
%   onset or end of any wave.
%
% Syntax:
%   t_cross = tangent_baseline_bound(x, fs, peak, a, b, level=lev)
%   t_cross = tangent_baseline_bound(x, fs, peak, a, b, line=segment_line(x, c, d))
%   t_cross = tangent_baseline_bound(x, fs, peak, a, b, level=lev, curve=model)
%   t_cross = tangent_baseline_bound(..., Name=Value)
%
% Inputs:
%   x: One curve (uV), vector (any orientation).
%   fs: Sampling frequency (Hz); accepted for a uniform signature with the
%       other bound functions, not used.
%   peak: 1-based sample index of the wave's peak.
%   a, b: 1-based search range (clipped into [2, numel(x) - 1]).
%   Name-Value options:
%   pol: The wave's polarity, +1 (default) or -1.
%   side: 'right' (default): the end (steepest descent in [peak, b]);
%       'left': the onset (steepest ascent in [a, peak]).
%   level: Baseline level (uV) the tangent is intersected with, e.g.
%       half_gaussian_bounds' level_left / level_right; [] or NaN: no level.
%   line: [slope per sample, value at sample index 0] of a straight
%       baseline (uV, segment_line) on the 1-based sample axis (index 0 is
%       one sample before the first sample), used instead of level; []: none.
%   curve: A smooth model of the wave on the same sample axis (NaN where
%       not fitted; model_curve), whose steepest point and tangent are used
%       instead of the samples of x; []: none.
%   min_span: The side's search range must span at least this many
%       samples (count). Default 3.
%
% Outputs:
%   t_cross: The boundary (fractional 1-based sample index), or NaN when
%       there is no baseline, the range is too short, the slope has the
%       wrong sign or is parallel to the baseline, or the model is NaN over
%       the range.
%
% Example:
%   % T-wave end of one lead of an average beat (T peak tp, search up to b),
%   % on the line fitted to the TP segment [c, d] that follows
%   t_end = tangent_baseline_bound(x, fs, tp, tp, b, line=segment_line(x, c, d));
%
% References:
%   P. M. Rautaharju, B. Surawicz, L. S. Gettes, AHA/ACCF/HRS
%   Recommendations for the standardization and interpretation of the
%   electrocardiogram, Part IV: the ST segment, T and U waves, and the QT
%   interval, Circulation 2009;119:e241-e250 (p. 5, the tangent method),
%   doi:10.1161/CIRCULATIONAHA.108.191096.
%
% Revision History:
%   2026: First release (ecg-diagnosis project, R98, inside
%       half_gaussian_bounds); MATLAB port of the Python version, moved to
%       OSET as its own function. A NaN level is read as no level; fs is
%       accepted but not used.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs
    peak (1,1) double
    a (1,1) double
    b (1,1) double
    opts.pol (1,1) double = 1
    opts.side {mustBeTextScalar} = 'right'
    opts.level = []
    opts.line = []
    opts.curve = []
    opts.min_span (1,1) double = 3
end
pol = opts.pol;
side = char(opts.side);
level = opts.level;
line = opts.line;
curve = opts.curve;
min_span = opts.min_span;
t_cross = NaN;
% Work on an upright wave: flip negative waves (and their level) so the onset rises and the end falls.
if pol >= 0
    sg = 1.0;
else
    sg = -1.0;
end
x = double(x(:)') * sg;
has_level = ~isempty(level) && isfinite(level);
has_line = ~isempty(line);
% Keep one sample off each end of the curve, where the gradient is a one-sided difference.
peak = fix(double(peak)); a = max(2, fix(double(a))); b = min(numel(x) - 1, fix(double(b)));
right = strcmp(side, 'right');
if right
    lo = peak; hi = b;
else
    lo = a; hi = peak;
end
% Baseline m t + c in the flipped frame: the straight line when given, otherwise the constant level.
if has_line
    m = sg * double(line(1)); c = sg * double(line(2));
elseif has_level
    m = 0.0; c = level * sg;
end
% No baseline, or too short a range on this side: no boundary.
if hi - lo < min_span || (~has_level && ~has_line)
    return
end
% The slope is taken from the smooth model when given; the recorded beat's derivative is noisy and overestimates it.
src = x;
if ~isempty(curve)
    src = double(curve(:)') * sg;
end
% Steepest point of the slope on this side: maximal descent after the peak (end) or maximal ascent before it
% (onset). A model that is NaN over the whole range (not fitted there) gives no boundary.
d = np_gradient(src);
seg = d(lo : hi);
if ~any(isfinite(seg))
    return
end
if right
    [~, j] = min(seg); % min and max skip NaN, as nanargmin / nanargmax
else
    [~, j] = max(seg);
end
i = lo + j - 1;
slope = d(i);
% A flat or wrong-signed slope means no wave edge in the range.
if slope == 0 || (right && slope > 0) || (~right && slope < 0)
    return
end
% The boundary is where the tangent src(i) + slope (t - i) meets the baseline m t + c; parallel lines never meet.
if slope == m
    return
end
t_cross = (c - src(i) + slope * i) / (slope - m);
end
