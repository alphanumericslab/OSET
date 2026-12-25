function on = zhang_start(s, a, b, w, pol)
% zhang_start - Onset of a wave by the time-reversed area indicator
%
%   Zhang et al. (2006) locate the end of a T wave as the maximum of an area
%   indicator: the area between the curve and its value at the candidate
%   sample over the w samples ending there, which peaks where a concave
%   wave meets its baseline. An onset is the end of the time-reversed wave, so
%   the onset of a wave whose (first) peak is at b, searched in [a, b], is the
%   end found by zhang_end on the reversed curve, mapped back to the forward
%   axis (sample t maps to n + 1 - t).
%
% Syntax:
%   on = zhang_start(s, a, b, w, pol)
%
% Inputs:
%   s: Curve (vector, any orientation)
%   a, b: Search range (1-based samples); b is the wave's peak
%   w: Window length of the area indicator (samples)
%   pol: Wave polarity (+1 or -1)
%
% Outputs:
%   on: The wave onset (1-based sample) or [] when zhang_end finds none
%
% References:
%   Zhang Q, Manriquez AI, Medigue C, Papelier Y, Sorine M. An algorithm for
%   robust and efficient location of T-wave ends in electrocardiograms. IEEE
%   Trans Biomed Eng 2006;53(12):2544-2552. doi:10.1109/TBME.2006.884644
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

s = s(:).';
n = numel(s);
% Reverse the curve: the onset becomes an end, sample t maps to n + 1 - t.
e = zhang_end(fliplr(s), n + 1 - b, n + 1 - a, w, pol);
if isempty(e)
    on = [];
else
    on = n + 1 - e;
end
end
