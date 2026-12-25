function k = knee(s, a, b)
% knee - Knee of a curve: the sample of a segment farthest from its chord
%
%   The sample in [a, b] farthest (in absolute vertical distance) from the
%   chord joining s(a) and s(b): the point where the curve departs most from a
%   straight line between the two ends. Used for the T onset (end of the ST
%   segment): between the J point and the T peak, the point where the ST-T
%   curve turns from the segment into the wave. The absolute distance makes
%   the rule work for T waves of either polarity. Returns a when the range has
%   no interior sample (b - a < 2).
%
% Syntax:
%   k = knee(s, a, b)
%
% Inputs:
%   s: Curve (vector, any orientation)
%   a, b: Segment (1-based samples, a <= b)
%
% Outputs:
%   k: The knee (1-based sample); the first on a tie
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if b - a < 2
    k = a;
    return
end
% Absolute distance, so a knee above or below the chord counts (ST-T curves of either sign).
% The chord's value at every sample of the segment.
t = a : b;
s = s(:).';
chord = s(a) + (s(b) - s(a)) * (t - a) / (b - a);
[~, i] = max(abs(s(a : b) - chord));
k = a + i - 1;
end
