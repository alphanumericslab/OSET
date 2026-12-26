function c = envelope_poly_peak(env, a, b, opts)
% envelope_poly_peak - Peak of a wave on its power envelope (a sign-free
%   curve: the RMS over leads, or |x| of one lead) from an even-order
%   polynomial fitted by least squares on the expected wave segment.
%
%   Biphasic P and T waves are a frequent cause of failed P and T
%   delineation: on the signal itself the peak can fall on either lobe. On
%   the sign-free power envelope the two lobes of a biphasic wave become one
%   smooth hump of the polynomial, so the peak does not jump between them.
%
%   A polynomial of even order (default 4) is fitted by least
%   squares (polyfit) to env(a:b), on a sample axis centered and scaled to
%   [-1, 1] so that the powers of t stay of order 1 and the least-squares
%   problem is well conditioned. The peak is the sample of [a, b] where the fitted
%   polynomial is largest. The low order smooths the noise and the notch
%   between the two lobes of a biphasic wave; it does not model the wave's
%   shape, so the peak is a robust location, not an exact extremum. The
%   input and output sample indices are 1-based.
%
% Syntax:
%   c = envelope_poly_peak(env, a, b)
%   c = envelope_poly_peak(env, a, b, Name=Value)
%
% Inputs:
%   env: The envelope (sign-free curve, e.g. the RMS over leads or |x| of
%       one lead), vector (any orientation).
%   a, b: 1-based sample indexes of the expected wave segment (inclusive;
%       clipped into the curve).
%   Name-Value options:
%   order: Order of the polynomial (even, so that it has one hump).
%       Default 4.
%
% Outputs:
%   c: 1-based sample index of the polynomial's largest value inside
%       [a, b]; NaN when the segment is shorter than order + 2 samples.
%
% Example:
%   % T-wave peak of an average beat (leads x samples, R peak at sample r),
%   % searched 100-450 ms after the R peak on the RMS curve over the leads
%   env = sqrt(mean(avg_beat.^2, 1));
%   t_peak = envelope_poly_peak(env, r + round(0.10 * fs), r + round(0.45 * fs));
%
% Revision History:
%   2026: First release (ecg-diagnosis project, R97); MATLAB port of the
%       Python version, moved to OSET
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    env {mustBeNumeric}
    a (1,1) double
    b (1,1) double
    opts.order (1,1) double = 4
end
order = opts.order;
env = double(env(:)');
% Clip the segment into the curve; the fit needs order + 2 samples, one more than the polynomial's coefficients.
a = max(1, fix(double(a))); b = min(numel(env), fix(double(b)));
if b - a + 1 < order + 2
    c = NaN;
    return
end
% Center the sample axis and scale it to [-1, 1] so that the powers of t stay of order 1 in the fit
% (the scale is at least 1 sample for the shortest segments).
t = a : b;
tc = (t - mean(t)) / max(1.0, (b - a) / 2.0);
cf = polyfit(tc, env(a : b), order);
% The peak is the largest value of the fitted polynomial on the segment's samples, back on the 1-based axis.
[~, j] = max(polyval(cf, tc));
c = a + j - 1;
end
