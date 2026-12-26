function [permutation, pairs] = component_matching_greedy(similarity)
% component_matching_greedy - One-to-one matching of the components of two sets, by decreasing similarity.
%
%   Source separation returns its components in an arbitrary order, so the
%   components of two runs (two segments of a recording, two algorithms)
%   must be paired before they are compared or concatenated. Given a matrix
%   of similarities between the components of the two sets (for example
%   from similarity_autocorr_spectral or similarity_sync_avg_cov), the pair
%   with the largest similarity is matched first, its row and column are
%   removed, and the search is repeated on what remains. Each component is
%   matched at most once, unlike the row-wise maximum, which can assign one
%   component of the second set to several of the first. The most reliable
%   pairs are fixed first; the optimal assignment (Hungarian algorithm)
%   instead maximizes the sum of the similarities, and can give up a clear
%   pair to improve the weak ones.
%
% Syntax:
%   [permutation, pairs] = component_matching_greedy(similarity)
%
% Inputs:
%   similarity: Similarity matrix (N1 x N2; larger is more similar, any
%       real values): entry (i, j) is the similarity of component i of the
%       first set and component j of the second. Without NaN.
%
% Outputs:
%   permutation: Binary matrix (N1 x N2) with a 1 at every matched pair: at
%       most one per row and per column, min(N1, N2) in all. For a square
%       matrix it is a permutation matrix, and permutation * x2 reorders the
%       components x2 (N2 x samples) of the second set as those of the
%       first.
%   pairs: Matched (row, column) indexes (min(N1, N2) x 2; 1-based), in the
%       order of the matching: by decreasing similarity.
%
% Notes:
%   - Among equal similarities the pair with the smallest row index, then
%     the smallest column index, is matched first (in both languages).
%   - Errors: 'component_matching_greedy:similarity' (not a matrix, or with
%     NaN).
%   - The Python component_matching_greedy gives the same results (with
%     0-based pairs).
%
% Example:
%   [permutation, pairs] = component_matching_greedy([0.9 0.8 0.1; 0.95 0.2 0.3; 0.1 0.2 0.7]);
%   pairs   % [2 1; 1 2; 3 3]
%
% Revision History:
%   2023: First release.
%   2026 (v5.1.0): First version in OSET: rectangular similarity matrices,
%       defined order of equal similarities, NaN rejected.
%
% Authors:
%   Giulia Baldazzi, 2023
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~isnumeric(similarity) && ~islogical(similarity) || ~ismatrix(similarity)
    error('component_matching_greedy:similarity', 'similarity should be a matrix (N1 x N2).');
end
s = double(similarity);
if any(isnan(s(:)))
    error('component_matching_greedy:similarity', 'similarity should not contain NaN.');
end
[n1, n2] = size(s);
permutation = zeros(n1, n2);
pairs = zeros(min(n1, n2), 2);
free = true(n1, n2);
for k = 1 : min(n1, n2)
    % Best pair among the rows and columns that are still free (first in row-major order)
    masked = s;
    masked(~free) = -Inf;
    masked = masked.'; % the linear index of the transpose runs along the rows
    [~, idx] = max(masked(:));
    [j, i] = ind2sub([n2, n1], idx);
    if ~free(i, j) % only -Inf similarities are left: take the first free pair
        idx = find(free.', 1);
        [j, i] = ind2sub([n2, n1], idx);
    end
    pairs(k, :) = [i, j];
    permutation(i, j) = 1;
    free(i, :) = false;
    free(:, j) = false;
end
end
