function arg = zhang_end(s, a, b, w, pol, floor_idx, edge_none)
% zhang_end - End of a wave by the area indicator of Zhang et al. (2006).
%
%   The argmax over t in [a, b] of pol * sum_{tau = t-w+1..t} (s(tau) - s(t)): the
%   area between the curve over the last w samples and its value at t is largest where
%   the wave has just ended (on the descending limb the samples of the window lie
%   above the current value and the area grows; past the end, on the flat
%   baseline, it shrinks again). Unlike threshold or tangent rules, the indicator
%   uses a whole window of samples and is therefore robust to noise and to the
%   wave's shape (Zhang et al. 2006). pol (+1 or -1) is the wave's polarity, w the window
%   (samples). With floor_idx (a sample index) the window starts no earlier than it
%   (the T end: the QRS offset, so that an early T peak within w of the QRS is not
%   dominated by the QRS samples). With edge_none, an argmax at b (the search's last
%   sample) is no end found: the wave runs past the window ([]). [] when the range is
%   empty.
%
% Syntax:
%   arg = zhang_end(s, a, b, w, pol)
%   arg = zhang_end(s, a, b, w, pol, floor_idx, edge_none)
%
% Inputs:
%   s: Curve (vector)
%   a, b: Search range (1-based samples)
%   w: Window length (samples)
%   pol: Wave polarity (+1 or -1)
%   floor_idx: First sample of any window (1-based), or [] (default: none)
%   edge_none: An argmax at b gives [] (default false)
%
% Outputs:
%   arg: The wave end (1-based sample) or []
%
% References:
%   Zhang Q, Manriquez AI, Medigue C, Papelier Y, Sorine M. An algorithm for robust and
%   efficient location of T-wave ends in electrocardiograms. IEEE Trans Biomed Eng
%   2006;53(12):2544-2552. doi:10.1109/TBME.2006.884644
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version (ecg_delineate_avg_beat).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 6, floor_idx = []; end
if nargin < 7 || isempty(edge_none), edge_none = false; end
arg = [];
if b <= a
    return
end
s = s(:).';
% Cumulative sum with a leading zero: the window sum over [lo, t] is c(t + 1) - c(lo).
c = [0, cumsum(s)];
if isempty(floor_idx)
    f0 = 1;
else
    f0 = floor_idx;
end
% Evaluate the indicator at every candidate end and keep its first maximum.
best = -Inf;
for t = a : b
    lo = max(f0, t - w + 1); % window [lo, t], truncated at the floor
    val = pol * ((c(t + 1) - c(lo)) - (t + 1 - lo) * s(t));
    if val > best
        best = val;
        arg = t;
    end
end
% A maximum at the last sample means the indicator was still rising: no end in range.
if edge_none && isequal(arg, b)
    arg = [];
end
end
