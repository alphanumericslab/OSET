function [first, last, lpol] = t_last_peak(y, a, b, frac, span)
% t_last_peak - Peaks of a lead's T wave, including a second component of opposite sign (biphasic T wave).
%
%   The largest |y| in [a, b] is the first peak; the last peak is the largest later
%   local extreme within span samples, with |y| >= frac times the largest and the sign
%   opposite to the largest (a second component), else the largest itself. Among
%   several such extremes the largest is kept (the earliest one on ties). The T end
%   is then searched after the last peak, with its polarity, so that the end of a
%   biphasic T wave is not placed between its two components.
%
% Syntax:
%   [first, last, lpol] = t_last_peak(y, a, b, frac, span)
%
% Inputs:
%   y: Lead (vector)
%   a, b: Search range (1-based samples)
%   frac: Fraction of the largest extreme (unitless)
%   span: Search span after the largest extreme (samples)
%
% Outputs:
%   first: The largest extreme (1-based sample)
%   last: The last component (1-based sample)
%   lpol: Polarity of the last component (+1 or -1)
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

% The first peak is the largest excursion of the search range.
seg = y(a : b);
[big, k] = max(abs(seg));
first = a + k - 1;
pol = sign(seg(k));
if pol == 0, pol = 1; end % a flat segment (zero peak) counts as positive
last = first;
lpol = pol;
% A later local extreme of opposite sign, large enough, within span: the largest such one (the earliest on ties)
% is the last peak.
for j = k + 1 : min(numel(seg) - 1, k - 1 + span) % j + 1 must lie in the segment
    if sign(seg(j)) == -pol && abs(seg(j)) >= frac * big && abs(seg(j)) >= abs(seg(j - 1)) ...
            && abs(seg(j)) >= abs(seg(j + 1)) && (last == first || abs(seg(j)) > abs(y(last)))
        last = a + j - 1;
        lpol = -pol;
    end
end
end
