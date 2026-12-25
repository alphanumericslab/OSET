function i = as_index(i, n)
% as_index - Round a (possibly fractional) 1-based sample index and clip it into [1, n].
%
%   A fiducial point (possibly interpolated, hence fractional) is turned into a valid index of
%   the beat. The rounding is that of the Python reference on its 0-based index (numpy rounding,
%   ties to even), so that both languages pick the same sample; an index outside the beat is
%   clipped to its first or last sample. An empty, non-numeric, NaN or infinite index is a
%   missing fiducial point (NaN). Only the first element of a vector i is used.
%
% Syntax:
%   i = as_index(i, n)
%
% Inputs:
%   i: sample index (1-based; fractional values are rounded), [] or NaN for none
%   n: length of the signal
%
% Outputs:
%   i: the index in [1, n], or NaN for a missing point
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with the
%       reviewed Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A missing point: empty, or not a number.
if isempty(i) || ~isnumeric(i) && ~islogical(i)
    i = NaN;
    return
end
v = double(i(1));
if ~isfinite(v)
    i = NaN;
    return
end
i = min(max(np_round(v - 1), 0), n - 1) + 1; % numpy rounding of the 0-based index
end
