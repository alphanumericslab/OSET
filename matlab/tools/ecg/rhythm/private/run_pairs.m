function [starts, lengths] = run_pairs(found)
% run_pairs - (starts, lengths) row vectors of an n x 2 list of [start, length] pairs.
%
%   Private helper of rhythm_runs (rhythm_runs._pairs of the Python
%   version): splits the [start, length] rows found by the run searches into
%   the two output row vectors of rhythm_runs, both 1 x 0 when there is no
%   run.
%
% Syntax:
%   [starts, lengths] = run_pairs(found)
%
% Inputs:
%   found: n x 2 matrix, one [start, length] pair per row.
%
% Outputs:
%   starts: 1 x n first beats.
%   lengths: 1 x n lengths.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(found)
    starts = zeros(1, 0);
    lengths = zeros(1, 0);
else
    starts = found(:, 1).';
    lengths = found(:, 2).';
end
end
