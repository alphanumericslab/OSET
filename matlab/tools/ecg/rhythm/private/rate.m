function r = rate(v)
% rate - 60000 / interval (bpm), element by element; NaN for a missing or non-positive interval.
%
%   _rhythm_common.rate of the Python version (applied element by element),
%   used by ecg_rate and rhythm_regularity: a mean RR or PP interval of
%   800 ms gives 75 per minute.
%
% Syntax:
%   r = rate(v)
%
% Inputs:
%   v: Interval(s) (ms), any shape.
%
% Outputs:
%   r: Rate(s) (beats per minute), the shape of v.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

MS_PER_MIN = 60000.0; % ms per minute
r = MS_PER_MIN./v;
r(isnan(v) | v <= 0) = NaN;
end
