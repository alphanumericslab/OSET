function knots = vcg_window_knots(start, stop)
% vcg_window_knots - The knots of a VCG window: start, every whole sample index strictly between, stop.
%
%   Private helper of the VCG window measures. The loop is read as a straight line between
%   samples, so a quantity integrated or traced over a fractional window [start, stop] is
%   exact when evaluated at these knots: the two (possibly fractional) ends and the recorded
%   samples between them. A whole-number end is not repeated among the inner samples.
%
% Syntax:
%   knots = vcg_window_knots(start, stop)
%
% Inputs:
%   start, stop: Window, as (fractional) sample indices.
%
% Outputs:
%   knots: Row vector [start, whole indices strictly inside, stop].
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: A redundant filter of the inner samples removed (the range is already strictly inside)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

inner = floor(start) + 1 : ceil(stop) - 1; % whole indices with start < i < stop
knots = [double(start), double(inner), double(stop)];
end
