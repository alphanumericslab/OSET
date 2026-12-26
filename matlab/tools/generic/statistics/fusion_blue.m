function [estimate, weights, info] = fusion_blue(values, calibration, opts)
% fusion_blue - Bias-corrected, non-negative minimum-variance (BLUE) fusion of
%   several methods' estimates of one quantity, with an optional outlier gate.
%
%   Method k gives the estimate x_k of a quantity whose true value is t, with
%   error e_k = x_k - t of bias b_k and error covariance S (between the methods),
%   both learned on training data by fusion_blue_fit. The bias-corrected estimates
%   y_k = x_k - b_k are fused as y = sum_k w_k y_k with the minimum-variance
%   weights w = S^-1 1 / (1' S^-1 1), of fused variance 1 / (1' S^-1 1): the best
%   linear unbiased estimate (BLUE; Aitken 1936; for correlated estimates of one
%   physical quantity, Lyons et al. 1988). This closed form holds for a
%   nonsingular S; a singular S is solved as a constrained problem (step 3
%   below). With a diagonal S (all cross-covariances zero) these are the
%   inverse-variance weights w_k = (1 / var_k) / sum_j (1 / var_j). There is no
%   prior on t, hence the name; with Gaussian errors and a flat prior on t, the
%   BLUE is also the Bayesian posterior mean of t, which is why the ECG wrapper
%   built on it (ecg_delineate_fusion_bayes) keeps the name "bayes" for API
%   stability.
%
%   Per observation (one row of values):
%   1. Present methods: those with a finite value, a finite bias and a usable
%      variance (finite and > 0; a zero variance has no finite inverse-variance
%      weight and a NaN one no weight at all). With none, the quantity is not
%      estimated (NaN).
%   2. Outlier gate (optional, before the weights): when at least
%      gate_min_methods methods are present, a method whose corrected estimate y_k
%      lies farther than gate from the median of the corrected estimates is left
%      out (a median of fewer methods cannot single out an outlier). When the gate
%      leaves out every method, the quantity is not estimated (NaN) and the event
%      "all methods gated out" is recorded. With gate_min_methods = 2 and two
%      methods present the median is their midpoint, so the gate is all or
%      nothing: both are kept or both are left out (e.g. corrected estimates 0 and
%      100 with gate 5).
%   3. Non-negative weights over the methods left: every subset of them is tried
%      (2^m - 1 subsets; at most 12 methods, 4095 subsets), each solved by
%      linsolve (LU factorization with partial pivoting, as numpy.linalg.solve,
%      LAPACK gesv), and the subset whose minimum-variance weights (min w' S w
%      subject to sum(w) = 1) are all >= -1e-12 (unitless) with the smallest
%      fused variance wins, so that a method strongly correlated with another
%      does not get a negative, extrapolating weight. A subset whose covariance
%      is singular (positive semidefinite only, e.g. two methods of errors e and
%      -e) is solved through the bordered (KKT) system of that problem with a
%      pseudo-inverse, its variance recomputed from the weights as w' S w; so a
%      feasible zero-variance combination is found (weights 0.5 and 0.5,
%      variance 0, for e and -e). Ties: a subset replaces the best so far only
%      when its variance is below best * (1 - 1e-12) (a relative tolerance, so
%      the weights do not depend on the units of the values: the same data in s
%      and in ms give the same weights), so within it the first subset of the
%      enumeration wins: smaller subsets first, and within a size the
%      lexicographic order of the method positions (over the methods left, in
%      calibration order). The methods left that are not in the winning subset
%      get weight 0.
%   4. Degenerate fallback: when no subset qualifies (non-finite weights from
%      both solves), the single method of smallest variance gets weight 1 (the
%      first on a tie). With every present method of usable variance a single
%      method always qualifies (a variance so small that 1 / variance overflows
%      is solved through the scaled bordered system), so this branch is a
%      safeguard.
%
%   The estimate is accumulated method by method in calibration order, est =
%   sum_k w_k y_k, over the methods left by the gate (weight 0 included), so that
%   it is reproducible bit for bit.
%
% Syntax:
%   [estimate, weights, info] = fusion_blue(values, calibration)
%   [estimate, weights, info] = fusion_blue(values, calibration, Name=Value)
%
% Inputs:
%   values: The methods' estimates, in the units of the calibration; NaN (or a
%       non-finite value) where a method has no estimate. An n x m matrix is n
%       observations x m methods; a vector of m entries (any orientation) is one
%       observation (with one method, n observations are an n x 1 column). The
%       columns are matched to the calibration's method_names by position. At most
%       12 methods (2^m - 1 subsets are searched).
%   calibration: A calibration struct of the schema of fusion_blue_fit (from
%       fusion_blue_fit or fusion_blue_load). Only method_names, bias and cov are
%       used here (NaN or [] for null); they are checked, with a symmetric cov that
%       is finite between any two methods of usable variance
%       (fusion_blue:calibration otherwise). A method with a non-finite bias or a
%       variance that is not finite and > 0 is never used.
%   Name-Value options:
%   gate: Outlier gate (units of the values, finite and > 0): a method farther
%       than this from the median of the bias-corrected estimates is left out.
%       Default []: no gate.
%   gate_min_methods: Fewest present methods (count, an integer >= 1; default 3)
%       for the gate to apply (2: all or nothing, see above).
%
% Outputs:
%   estimate: n x 1 fused values (units of the values), NaN when nothing is
%       estimated (no present method, or every method gated out); a scalar for one
%       observation.
%   weights: n x m weights (1 x m for one observation); 0 for the methods not
%       used. The weights of an estimated observation are non-negative and sum to
%       1 (up to rounding).
%   info: Struct per observation:
%       present: n x m logical, the method gives a value and has a finite bias and
%           a usable variance;
%       gated: n x m logical, the method is present and left out by the gate;
%       used: n x m logical, the methods the weights are computed over (present,
%           not gated; a used method may get weight 0 when the non-negative subset
%           leaves it out);
%       variance: n x 1 fused variance (units^2), NaN when not estimated;
%       events: n x 1 cell array, each a cell array of the gate events ('all
%           methods gated out'); for one observation, the cell array of its events.
%
%   Errors (Python: ValueError, TypeError, FusionCalibrationError):
%   fusion_blue:values (not m columns), fusion_blue:methods (more than 12
%   methods), fusion_blue:gate, fusion_blue:gate_min_methods (a bad value or
%   type), fusion_blue:calibration (a calibration that does not follow the
%   schema).
%
% References:
%   Aitken AC. On least squares and linear combination of observations. Proc R Soc
%   Edinb 1936;55:42-48. doi:10.1017/S0370164600014346
%   Lyons L, Gibaut D, Clifford P. How to combine correlated estimates of a single
%   physical quantity. Nucl Instrum Methods Phys Res A 1988;270(1):110-117.
%   doi:10.1016/0168-9002(88)90018-6
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project: the fusion of
%       ecg_delineate_fusion_bayes made generic); the tie test of the subset
%       search is relative to the best variance, so the weights are unit-free
%   2026-12-24: A singular (positive semidefinite) subset covariance is solved
%       through the bordered (KKT) system with a pseudo-inverse instead of being
%       skipped, so a feasible zero-variance combination is found
%   2026 (v5.1.0): Help: the closed-form weights are stated for a nonsingular
%       covariance; "has no estimate" for a missing value.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    values
    calibration
    opts.gate = []
    opts.gate_min_methods = 3
end
max_methods = 12;                % 2^12 - 1 = 4095 subsets
gated_out_event = 'all methods gated out';
[~, bias, S] = runtime_parts(calibration, 'fusion_blue');
m = numel(bias);
x = double(values);
if ismatrix(x) && size(x, 2) == m
    X = x;
elseif isvector(x) && numel(x) == m
    X = x(:).';                  % one observation, a column of m
else
    error('fusion_blue:values', 'values: %d methods (columns) expected by the calibration, got shape %s', m, ...
        shape(x));
end
if m > max_methods
    error('fusion_blue:methods', 'calibration: %d methods, at most %d (2^m - 1 subsets are searched)', m, ...
        max_methods);
end
gate = opts.gate;
no_gate = isnumeric(gate) && isempty(gate);
if ~no_gate && ~(isnumeric(gate) && isreal(gate) && isscalar(gate))
    error('fusion_blue:gate', 'gate: %s is not a number or None', repr(gate));
end
if ~no_gate && ~(isfinite(gate) && gate > 0)
    error('fusion_blue:gate', 'gate: %s is not finite and > 0', repr(gate));
end
g = opts.gate_min_methods;
if ~(isnumeric(g) && isreal(g) && isscalar(g) && isfinite(g) && g == fix(g))
    error('fusion_blue:gate_min_methods', 'gate_min_methods: %s is not an integer', repr(g));
end
if g < 1
    error('fusion_blue:gate_min_methods', 'gate_min_methods: %s is not >= 1', repr(g));
end
n = size(X, 1);
% Step 1: the methods the calibration can weight (finite bias, usable variance), then those giving a value.
calibrated = isfinite(bias) & usable_variance(diag(S).');
present = isfinite(X) & calibrated;
Y = X - bias;                    % bias-corrected estimates (NaN where absent)
gated = false(n, m);
events = repmat({cell(1, 0)}, n, 1);
% Step 2: the outlier gate, row by row, around the median of the present corrected estimates.
if ~no_gate
    for i = 1 : n
        if sum(present(i, :)) >= g
            med = np_median(Y(i, present(i, :)));
            gated(i, :) = present(i, :) & ~(abs(Y(i, :) - med) <= gate);
            if ~any(present(i, :) & ~gated(i, :))
                events{i}{end + 1} = gated_out_event;
            end
        end
    end
end
used = present & ~gated;
% Step 3: the non-negative BLUE weights depend only on the set of methods used: one search per distinct set.
W = zeros(n, m);
variance = NaN(n, 1);
cache = containers.Map();
for i = 1 : n
    idx = find(used(i, :));
    if isempty(idx)
        continue
    end
    key = sprintf('%d,', idx);
    if ~isKey(cache, key)
        [w, kept, v] = blue_weights(S, idx, 'fusion_blue');
        cache(key) = {w, kept, v};
    end
    c = cache(key);
    W(i, c{2}) = c{1};           % every used method has a usable variance: kept is idx
    variance(i) = c{3};
end
% The estimate, accumulated in calibration order over the methods used (x + 0 leaves x unchanged).
estimate = zeros(n, 1);
for j = 1 : m
    t = zeros(n, 1);
    t(used(:, j)) = W(used(:, j), j) .* Y(used(:, j), j);
    estimate = estimate + t;
end
estimate(~any(used, 2)) = NaN;   % nothing estimated
weights = W;
info = struct('present', present, 'gated', gated, 'used', used, 'variance', variance);
if n == 1
    info.events = events{1};
else
    info.events = events;
end
end

function s = shape(x)
% The size of an array written as a Python shape.
s = ['(' strjoin(arrayfun(@num2str, size(x), 'UniformOutput', false), ', ') ')'];
end

function s = repr(v)
% A value written as Python's repr writes it.
if ischar(v) || (isstring(v) && isscalar(v))
    s = ['''' char(v) ''''];
elseif islogical(v) && isscalar(v)
    s = char(string(v));
    s(1) = upper(s(1));
elseif isnumeric(v) && isscalar(v)
    s = num2str(v, 17);
else
    s = sprintf('<%s>', class(v));
end
end
