function [centers, U, obj_fcn] = fuzzy_c_means(data, num_clusters, exponent, max_iter, min_improvement)
% fuzzy_c_means - Fuzzy c-means clustering (Bezdek's algorithm).
%
%   Partitions N observations into num_clusters fuzzy clusters by
%   minimizing the objective
%     J_m = sum_k sum_n U(k, n)^m * ||x_n - c_k||^2,
%   where U(k, n) in [0, 1] is the membership of observation n in cluster k
%   (memberships of an observation sum to 1), c_k the cluster centers and
%   m > 1 the fuzzy partition exponent (m -> 1 approaches hard k-means;
%   larger m gives softer partitions). The memberships are initialized at
%   random (uniform values from rand, normalized per observation); each
%   iteration then alternates the two optimality conditions of J_m:
%   - centers: the U.^m weighted means of the data;
%   - memberships: proportional to dist.^(-2/(m-1)), with dist the
%     Euclidean distances to the centers.
%   The iterations stop when the objective (computed with the centers of
%   the current iteration) changes by at most min_improvement. Up to
%   rounding, this is the default (Euclidean) configuration of fcm in
%   MATLAB's Fuzzy Logic Toolbox, from the same random state; OSET uses it
%   so that no toolbox is needed (e.g., to cluster the beat morphologies
%   and the wave detection scores in the LSIM ECG delineators).
%
% Syntax:
%   [centers, U, obj_fcn] = fuzzy_c_means(data, num_clusters)
%   [centers, U, obj_fcn] = fuzzy_c_means(data, num_clusters, exponent, max_iter, min_improvement)
%
% Inputs:
%   data: N x D data matrix (one observation per row; a column vector is
%       N scalar observations).
%   num_clusters: Number of clusters (at most N).
%   exponent: Fuzzy partition exponent m > 1 (default 2).
%   max_iter: Maximum number of iterations, at least 1 (default 100).
%   min_improvement: The iterations stop when the objective function changes
%       by at most this value between two iterations, in the units of the
%       data squared (default 1e-5).
%   Empty inputs take the defaults.
%
% Outputs:
%   centers: num_clusters x D cluster centers.
%   U: num_clusters x N fuzzy partition matrix (memberships; columns sum to 1).
%   obj_fcn: Objective function value at each iteration (column vector).
%
% Notes:
%   - The result depends on the state of the random number generator (set
%     it with rng for reproducible results).
%   - An error is raised for exponent <= 1, more clusters than
%     observations or max_iter < 1. Distances are floored at eps, so an observation on a
%     center gets (almost) full membership of that cluster instead of a
%     division by zero; when dist^(-2/(exponent-1)) overflows (an exponent
%     close to 1) or the sum of these terms over the centers underflows (zero
%     or subnormal: large distances, e.g. after a change of units) or is not
%     finite, the memberships of that observation are computed from its
%     distances relative to the nearest center (the same values, without the
%     overflow or underflow that made them NaN), so the memberships do not
%     depend on the scale of the data. The stopping threshold min_improvement
%     is in the units of the data squared: scale it with the data for the
%     same iterations.
%
% Example:
%   % two well-separated groups of 2-D features (e.g., amplitude and width
%   % of two beat morphologies)
%   rng(0); [c, U] = fuzzy_c_means([randn(50, 2); randn(50, 2) + 4], 2);
%   [~, label] = max(U);   % hard labels from the largest membership
%
% References:
%   J. C. Bezdek (1981). Pattern Recognition with Fuzzy Objective Function
%       Algorithms. Plenum Press, New York.
%
% Revision History:
%   2026: First release (replaces the Fuzzy Logic Toolbox fcm in the LSIM
%       ECG delineators)
%   2026: Memberships without overflow for an exponent close to 1 (they were
%       NaN for an observation on a center)
%   2026-12-24: Memberships without underflow: the distances of an
%       observation are also taken relative to its nearest center when the
%       sum of dist^(-2/(exponent-1)) is zero, subnormal or not finite (all
%       its terms underflowed after a change of units, e.g. the data in uV
%       instead of mV, which made the memberships and centers NaN); the
%       results no longer depend on the scale of the data
%   2026 (v5.1.0): max_iter below 1 raises an error (fuzzy_c_means:maxIter;
%       the outputs were unassigned; an unbound variable in Python). Results
%       unchanged.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(exponent)
    exponent = 2;
end
if nargin < 4 || isempty(max_iter)
    max_iter = 100;
end
if nargin < 5 || isempty(min_improvement)
    min_improvement = 1e-5;
end
if exponent <= 1
    error('fuzzy_c_means:exponent', 'The exponent must be greater than 1.');
end
if num_clusters > size(data, 1)
    error('fuzzy_c_means:clusters', 'More clusters than observations.');
end
if max_iter < 1
    error('fuzzy_c_means:maxIter', 'max_iter must be at least 1.');
end

% Random initial memberships, normalized per observation.
N = size(data, 1);
U = rand(num_clusters, N);
U = U ./ sum(U, 1);
obj_fcn = zeros(max_iter, 1);
for it = 1 : max_iter
    % Centers: membership-weighted means of the data.
    W = U.^exponent;
    centers = (W * data) ./ sum(W, 2);
    % Euclidean distances of every observation to every center.
    dist = zeros(num_clusters, N);
    for k = 1 : num_clusters
        dist(k, :) = sqrt(sum((data - centers(k, :)).^2, 2))';
    end
    obj_fcn(it) = sum(sum(dist.^2 .* max(W, eps)));
    % Memberships proportional to dist^(-2/(m-1)); the eps floor avoids a
    % division by zero for an observation on a center.
    g = max(dist, eps).^(-2 / (exponent - 1));
    total = sum(g, 1);
    over = any(isinf(g), 1) | ~isfinite(total) | total < realmin;
    if any(over)
        % dist^(-2/(m-1)) overflows for an observation (almost) on a center
        % (exponent close to 1), and Inf/Inf would make its memberships NaN; or
        % it underflows for every center (large distances, exponent close to 1),
        % and 0/0 would make them NaN: the same memberships from the distances
        % relative to the nearest center (the nearest gets the term 1, so the
        % sum is at least 1)
        dn = max(dist(:, over), eps);
        g(:, over) = (dn ./ min(dn, [], 1)).^(-2 / (exponent - 1));
    end
    U = g ./ sum(g, 1);
    % Stop when the objective no longer improves (or becomes undefined).
    if it > 1 && (abs(obj_fcn(it) - obj_fcn(it - 1)) <= min_improvement || isnan(obj_fcn(it) - obj_fcn(it - 1)))
        break
    end
end
obj_fcn = obj_fcn(1 : it);
