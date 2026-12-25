function c = ncc(a, b)
% ncc - Normalised cross-correlation of two multilead segments of the same size.
%
%   Each channel's (row's) mean is removed, then the correlation is taken over all
%   channels and samples together, so the leads with the larger deflections weigh
%   more. The result lies in [-1, 1]; -1 (the worst match) when either segment is
%   flat. Used by ecg_beat_points_template to find, for each beat and wave,
%   the lag at which the beat best matches the delineated template.
%
% Syntax:
%   c = ncc(a, b)
%
% Inputs:
%   a, b: Channels x samples segments (same size)
%
% Outputs:
%   c: Normalised cross-correlation (scalar, unitless)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Remove each lead's mean, so that a baseline offset does not count as similarity
a = a - mean(a, 2);
b = b - mean(b, 2);
da = sqrt(sum(a(:) .* a(:)));
db = sqrt(sum(b(:) .* b(:)));
% A flat segment has no shape to match: the worst score
if da == 0 || db == 0
    c = -1;
    return
end
% One correlation over all leads and samples (larger leads weigh more)
c = sum(a(:) .* b(:)) / (da * db);
end
