function ln = segment_line(x, a, b)
% segment_line - The least-squares straight line through a segment of a
%   curve, as [slope per sample, value at sample index 0]: the baseline
%   beside a wave, for the tangent intersection of tangent_baseline_bound.
%
%   The baseline next to a wave (e.g. the PR or TP segment) is modelled as a
%   straight line, so that a slow drift of the isoelectric level does not bias
%   the wave boundary found where the wave's tangent meets it. The line is
%   fitted by least squares on the absolute 1-based sample axis, so its value
%   at sample t is slope t + value at 0, the form tangent_baseline_bound
%   intersects with its tangent. A segment shorter than 3 samples gives a
%   constant level (slope 0, the mean of its samples): two points would fit
%   any line exactly, and the slope would follow the noise. The value at index
%   0 is the value one sample before the curve's first sample: the Python
%   version's value at its 0-based sample 0 is ln(2) + ln(1) here.
%
% Syntax:
%   ln = segment_line(x, a, b)
%
% Inputs:
%   x: One curve (any unit), vector (any orientation).
%   a, b: 1-based sample indexes of the segment (inclusive; truncated to
%       integers and clipped into the curve).
%
% Outputs:
%   ln: [slope per sample, value at sample index 0], in the unit of x (slope:
%       unit of x per sample); [0, mean] when the segment has fewer than 3
%       samples; [] when it is empty (b < a after clipping).
%
% Example:
%   % Isoelectric line over the 40 ms before a QRS onset q of an ECG beat at fs:
%   ln = segment_line(beat, q - round(0.04 * fs), q);
%   level_at_q = ln(1) * q + ln(2);
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = double(x(:)');
% Clip the segment into the curve; nothing left gives no line.
a = max(1, fix(double(a))); b = min(numel(x), fix(double(b)));
if b < a
    ln = [];
    return
end
% Fewer than 3 samples: a constant level, the mean of the samples.
if b - a < 2
    ln = [0.0, mean(x(a : b))];
    return
end
% Least-squares line on the absolute sample axis (ln(2) is the value at index 0, not at a).
ln = polyfit(a : b, x(a : b), 1);
end
