function [w, kept, fused_var] = blue_weights(S, idx, who)
% blue_weights - Non-negative minimum-variance (BLUE) weights of the methods idx
%   of an error covariance matrix S, and the fused variance.
%
%   Only the methods of idx with a usable variance (finite and > 0) are weighted;
%   when none has one, nothing is weighted (w and kept empty, fused_var NaN).
%   Every subset of those methods is tried; a subset counts when its
%   minimum-variance weights (min w' S_sub w subject to sum(w) = 1) are all
%   >= -weight_eps (unitless) and its variance is finite and >= 0. Each subset
%   is solved by linsolve (LU factorisation with partial pivoting, as
%   numpy.linalg.solve, LAPACK gesv): w = S_sub^-1 1 / (1' S_sub^-1 1), variance
%   1 / (1' S_sub^-1 1). When that solve is not finite (a singular S_sub: the
%   covariance is only positive semidefinite), 1' S_sub^-1 1 is not positive, or
%   the variance w' S_sub w recomputed from the weights differs from
%   1 / (1' S_sub^-1 1) by more than constraint_rtol times the largest variance of
%   the subset (the LU solve of a numerically singular S_sub), the subset is
%   solved through the bordered (KKT) system [S_sub / s, 1; 1', 0] [w; lambda] =
%   [0; 1] with s the largest variance of the subset (unit-free) and the
%   pseudo-inverse of the bordered matrix (its SVD, singular values up to
%   (k + 1) eps times the largest set to zero: the minimum-norm solution, a
%   minimiser of the convex problem); the constraint is checked
%   (|sum(w) - 1| <= constraint_rtol, then w / sum(w)) and the variance
%   recomputed from the weights as w' S_sub w (0 when rounding makes it
%   negative). So two methods of errors e and -e get weights (0.5, 0.5) and
%   variance 0. Ties: a subset replaces the best so far only when its variance
%   is below best * (1 - weight_eps), a relative tolerance, so the choice is the
%   same in any units; within it the earlier subset of the enumeration wins:
%   smaller subsets first, and within a size the lexicographic order of the
%   positions in idx (nchoosek, as itertools.combinations). When no subset
%   counts (non-finite weights from both solves), the single method of smallest
%   variance gets weight 1 (the first in idx on a tie). At most 12 methods.
%
%   Discarding the subsets with a negative weight keeps the fused estimate an
%   interpolation of the methods' estimates: with two strongly correlated
%   methods the unconstrained BLUE extrapolates beyond them, which amplifies any
%   error of the calibration.
%
% Syntax:
%   [w, kept, fused_var] = blue_weights(S, idx, who)
%
% Inputs:
%   S: Error covariance between the methods (units^2), m x m
%   idx: Methods to weight (1-based indices into S); [] for all
%   who: Name of the calling function, the prefix of the error identifier
%
% Outputs:
%   w: Row vector of the weights of the methods kept (0 for a kept method outside
%       the best subset)
%   kept: Row vector of the methods kept (1-based indices into S, in the order of
%       idx): idx without the methods of unusable variance
%   fused_var: Variance of the fused estimate (units^2); NaN when nothing is kept
%
%   Errors: <who>:methods (more than 12 methods kept).
%
% References:
%   Aitken AC. On least squares and linear combination of observations. Proc R Soc
%   Edinb 1936;55:42-48. doi:10.1017/S0370164600014346
%   Lyons L, Gibaut D, Clifford P. How to combine correlated estimates of a single
%   physical quantity. Nucl Instrum Methods Phys Res A 1988;270(1):110-117.
%   doi:10.1016/0168-9002(88)90018-6
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); moved to
%       generic/statistics/private with the generic fusion_blue: nothing is
%       weighted when no method has a usable variance, at most 12 methods, and
%       the tie test is relative to the best variance (unit-free weights)
%   2026-12-24: A subset whose covariance is singular (or whose LU solve is not
%       finite, positive and consistent) is solved through the bordered (KKT)
%       system with a pseudo-inverse, its variance recomputed as w' S w,
%       instead of being skipped: a positive semidefinite covariance with a
%       feasible zero-variance combination gets its minimum-variance weights
%       (pre-release review, item 04)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

weight_eps = 1e-12;              % unitless: the weight test, and the relative tolerance of the tie test
max_methods = 12;                % 2^12 - 1 = 4095 subsets
constraint_rtol = 1e-9;          % unitless: |sum(w) - 1| of the pseudo-inverse solve, and the consistency test
S = double(S);
if isempty(idx)
    idx = 1 : size(S, 1);
end
idx = idx(:).';
d = diag(S).';
idx = idx(usable_variance(d(idx)));
kept = idx;
if isempty(idx)                  % nothing to weight
    w = []; fused_var = NaN;
    return
end
if numel(idx) > max_methods
    error([who ':methods'], 'fusion: %d methods, at most %d (2^m - 1 subsets are searched)', numel(idx), ...
        max_methods);
end
% Exhaustive search over the subsets (2^m - 1; m is small): the BLUE of a subset is w = S_sub^-1 1 / (1' S_sub^-1
% 1), with variance 1 / (1' S_sub^-1 1); the best subset with no negative weight wins, so that two strongly
% correlated methods do not get an extrapolating negative weight.
best_sub = []; best_w = []; best_var = Inf; found = false;
for r = 1 : numel(idx)
    if isscalar(idx)
        subs = idx;
    else
        subs = nchoosek(idx, r);         % lexicographic, as itertools.combinations
    end
    for s = 1 : size(subs, 1)
        sub = subs(s, :);
        [ws, var] = subset_weights(S(sub, sub), constraint_rtol);
        if isempty(ws) || any(ws < -weight_eps)
            continue
        end
        % Only a variance smaller by more than the relative weight_eps replaces the best so far (the tie order
        % above); a relative tolerance keeps the choice independent of the units of the values.
        if ~found || var < best_var * (1.0 - weight_eps)
            best_sub = sub; best_w = ws; best_var = var; found = true;
        end
    end
end
if ~found
    % degenerate S: the method of smallest variance (all of idx are finite)
    [~, k] = min(d(idx));
    w = double(idx == idx(k));
    fused_var = S(idx(k), idx(k));
    return
end
w = zeros(1, numel(idx));
[tf, loc] = ismember(idx, best_sub);
w(tf) = best_w(loc(tf));
fused_var = best_var;
end

function [w, var] = subset_weights(Ss, constraint_rtol)
% Weights (row) and variance minimising w' Ss w subject to sum(w) = 1 for the
% covariance Ss of a subset (positive variances on its diagonal); [] and NaN when
% no finite solution is found (see blue_weights).
k = size(Ss, 1);
scale = max(diag(Ss));
% LU with partial pivoting; an exactly singular Ss gives non-finite values (numpy raises)
[a, ~] = linsolve(Ss, ones(k, 1));
tot = np_sum(a);
% 1' Ss^-1 1 must be finite and positive for a variance; the weights must be finite; and the variance w' Ss w
% recomputed from the weights must agree with 1 / tot (it does not when the LU solve of a numerically singular Ss
% returned rounding noise).
if isfinite(tot) && tot > 0 && all(isfinite(a))
    w = a.' / tot;
    if abs(w * Ss * w.' - 1.0 / tot) <= constraint_rtol * scale
        var = 1.0 / tot;
        return
    end
end
% Singular (positive semidefinite) Ss: the bordered system of the constrained problem, scaled to unit-free
% entries, solved with its pseudo-inverse (minimum-norm solution).
K = [Ss / scale, ones(k, 1); ones(1, k), 0];
b = [zeros(k, 1); 1];
[U, sv, V] = svd(K);
sv = diag(sv);
keep = sv > (k + 1) * eps * sv(1);
sol = V(:, keep) * ((U(:, keep).' * b) ./ sv(keep));
w = sol(1 : k).';
tot = sum(w);
if ~all(isfinite(w)) || abs(tot - 1.0) > constraint_rtol
    w = []; var = NaN;
    return
end
w = w / tot;
var = w * Ss * w.';
if ~isfinite(var)
    w = []; var = NaN;
    return
end
var = max(var, 0);
end

function t = np_sum(r)
% numpy's sum of a short float vector, in its order (bit for bit): sequential below 8 elements, otherwise 8 partial
% sums added as a tree, then the rest (numpy's pairwise summation).
n = numel(r);
if n < 8
    t = 0;
    for i = 1 : n
        t = t + r(i);
    end
else
    p = r(1 : 8);
    i = 9;
    while i <= n - mod(n, 8)
        p = p + r(i : i + 7);
        i = i + 8;
    end
    t = ((p(1) + p(2)) + (p(3) + p(4))) + ((p(5) + p(6)) + (p(7) + p(8)));
    for j = i : n
        t = t + r(j);
    end
end
end
