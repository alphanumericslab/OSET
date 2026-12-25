function m = mode_smallest(vals)
% mode_smallest - Most frequent value of a non-empty vector; the smallest one on ties.
%
%   Port of rhythm_regularity._mode of the Python version (renamed: mode is a
%   MATLAB function). The values are counted with unique/accumarray; the
%   smallest one on ties is a deterministic rule, independent of the order of
%   the vector (MATLAB's mode follows the same rule).
%
% Syntax:
%   m = mode_smallest(vals)
%
% Inputs:
%   vals: Non-empty numeric vector (counts, without NaN).
%
% Outputs:
%   m: The most frequent value.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[u, ~, j] = unique(vals(:));
counts = accumarray(j, 1);
% unique sorts its values, so the first of the most frequent ones is the smallest.
m = u(find(counts == max(counts), 1));
end
