function tests = test_fusion_blue
% test_fusion_blue - Unit tests of fusion_blue, fusion_blue_fit and
%   fusion_blue_load: the BLUE weights against the closed form, the
%   non-negativity constraint, the tie order, the degenerate fallback, unusable
%   variances, the outlier gate, the vectorised form, and the fit with its schema
%   and strict loader (mirrors python/tests/unit/test_fusion_blue.py).
%
% Revision History:
%   2026: First version (MATLAB port of the Python tests, migration step 4a)
%   2026: The relative tie rule: units invariance and the near tie at any scale
%       (OSET review item 150; migration step 4b)
%   2026-12-24: Singular positive semidefinite covariances (pre-release review,
%       item 04): perfect +/- correlation, unequal scales, near-singular
%       perturbation, permutation, missing methods, unit rescaling
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tests = functiontests(localfunctions);
end

function setup(tc)
tc.TestData.dir = tempname;
mkdir(tc.TestData.dir);
end

function teardown(tc)
rmdir(tc.TestData.dir, 's');
end

function cal = mkcal(S, bias, names)
% The run-time part of a calibration (method_names, bias, cov).
m = size(S, 1);
if nargin < 2 || isempty(bias), bias = zeros(1, m); end
if nargin < 3, names = arrayfun(@(j) char('a' + j - 1), 1 : m, 'UniformOutput', false); end
cal = struct('method_names', {names}, 'bias', bias, 'cov', S);
end

function [w, v] = closed_form(S)
% Unconstrained BLUE weights S^-1 1 / (1' S^-1 1) and fused variance 1 / (1' S^-1 1).
a = S \ ones(size(S, 1), 1);
w = (a / sum(a)).';
v = 1 / sum(a);
end

function test_known_answer_against_closed_form(tc)
tol = 1e-12;                     % unitless: agreement of the weights with the closed form
for S = {[4 1; 1 9], [4 1 0.5; 1 9 -1; 0.5 -1 16]}
    S = S{1}; %#ok<FXSET>
    m = size(S, 1);
    bias = 0 : m - 1;            % units
    x = [10 12 9];
    x = x(1 : m);
    [w0, v0] = closed_form(S);
    tc.verifyTrue(all(w0 > 0));  % every unconstrained weight is positive here
    [est, w, info] = fusion_blue(x, mkcal(S, bias));
    tc.verifyEqual(w, w0, 'AbsTol', tol);
    tc.verifyEqual(info.variance, v0, 'RelTol', tol);
    tc.verifyEqual(est, w0 * (x - bias).', 'RelTol', tol);
    tc.verifyTrue(all(info.used));
    tc.verifyEmpty(info.events);
end
end

function test_diagonal_is_inverse_variance(tc)
v = [1 4 16];
[~, w, info] = fusion_blue([0 0 0], mkcal(diag(v)));
tc.verifyEqual(w, (1 ./ v) / sum(1 ./ v), 'AbsTol', 1e-12);
tc.verifyEqual(info.variance, 1 / sum(1 ./ v), 'RelTol', 1e-12);
end

function test_weights_are_non_negative(tc)
% var 1 and 4 with correlation 0.9: the unconstrained weight of b is negative (S^-1 1 ~ [2.2, -0.8])
S = [1 1.8; 1.8 4];
w0 = closed_form(S);
tc.verifyLessThan(w0(2), 0);
[est, w, info] = fusion_blue([5 50], mkcal(S));
tc.verifyEqual(w, [1 0]);
tc.verifyEqual(est, 5);
tc.verifyEqual(info.variance, 1);
tc.verifyTrue(all(info.used));   % b is used, with weight 0
end

function test_tie_order(tc)
% Perfectly correlated equal methods (singular pair): the singletons tie and the first position wins.
[~, w, info] = fusion_blue([1 2], mkcal([1 1; 1 1]));
tc.verifyEqual(w, [1 0]);
tc.verifyEqual(info.variance, 1);
% b smaller by less than 1e-12 relative to the best is a tie (a kept); by more, b wins
small = 1e-12 / 2;
[~, w] = fusion_blue([1 2], mkcal([1 1; 1 1 - small]));
tc.verifyEqual(w, [1 0]);
[~, w] = fusion_blue([1 2], mkcal([1 1; 1 1 - 1e-6]));
tc.verifyEqual(w, [0 1]);
% Within a size, the lexicographic order of the positions: {b, c} and {a, c} tie, {a, b} is singular.
[~, w, info] = fusion_blue([1 2 3], mkcal([1 1 0; 1 1 0; 0 0 1]));
tc.verifyEqual(w, [0.5 0 0.5]);
tc.verifyEqual(info.variance, 0.5);
end

function test_tie_rule_is_relative(tc)
% The same relative margin decides at any scale of the variances (review item 150; as the Python
% test_tie_rule_is_relative): a tie at 1 units^2 is a tie at 1e-8 and 1e8. At 1e8 the margin 5e-13 relative is
% 5e-5 units^2 (b would win under an absolute 1e-12 test); at 1e-8 the margin 1e-6 relative is 1e-14 units^2 (a
% would be kept under it).
weight_eps = 1e-12;              % unitless: the relative tie tolerance of blue_weights
for scale = [1e-8 1 1e8]         % units^2
    [~, w] = fusion_blue([1 2], mkcal(scale * [1 1; 1 1 - weight_eps / 2]));
    tc.verifyEqual(w, [1 0], sprintf('near tie kept a at scale %g', scale));
    [~, w] = fusion_blue([1 2], mkcal(scale * [1 1; 1 1 - 1e-6]));
    tc.verifyEqual(w, [0 1], sprintf('b wins at scale %g', scale));
end
end

function test_same_weights_in_seconds_and_milliseconds(tc)
% The review's example (item 150; as the Python test): S = sigma^2 [1 rho; rho 1] with rho = 1 - 1e-6 and x =
% (0.100, 0.102) s. The pair's variance sigma^2 (1 + rho) / 2 is below a singleton's by sigma^2 (1 - rho) / 2 =
% 5e-13 s^2 at sigma = 1 ms, under an absolute 1e-12 but far over it in ms^2 (5e-7): only a relative tie test
% gives one answer.
rho = 1 - 1e-6;
R = [1 rho; rho 1];
sigma_s = 1e-3;                  % s
ms_per_s = 1e3;                  % ms per s
x_s = [0.100 0.102];             % s
[est_s, w_s, info_s] = fusion_blue(x_s, mkcal(sigma_s ^ 2 * R));
[est_ms, w_ms, info_ms] = fusion_blue(x_s * ms_per_s, mkcal((sigma_s * ms_per_s) ^ 2 * R));
% S is near singular (condition number about 2 / (1 - rho) = 2e6), so the solves agree to about 2e6 * 2.2e-16
cond_tol = 1e-9;                 % unitless
tc.verifyEqual(w_s, [0.5 0.5], 'AbsTol', cond_tol);
tc.verifyEqual(w_ms, w_s, 'AbsTol', cond_tol);
tc.verifyEqual(est_ms, est_s * ms_per_s, 'RelTol', cond_tol);
tc.verifyEqual(info_ms.variance, info_s.variance * ms_per_s ^ 2, 'RelTol', cond_tol);
end

function test_degenerate_fallback(tc)
% Variances so small that 1 / var overflows: the LU solve fails, the bordered (KKT) solve of the scaled subset
% gives the BLUE weights (inverse-variance 1/2 : 1 : 1), the variance recomputed from them (subnormal: coarse).
% (The Python test also forces the safeguard branch, no subset solvable, by replacing the subset solver.)
tiny = 1e-320;                   % units^2: subnormal, 1 / tiny is Inf
tol = 1e-12;                     % unitless
[est, w, info] = fusion_blue([1 2 3], mkcal(diag([2 * tiny, tiny, tiny])));
tc.verifyEqual(w, [0.2 0.4 0.4], 'AbsTol', tol);
tc.verifyEqual(est, 2.2, 'RelTol', tol);
tc.verifyEqual(info.variance, 0.4 * tiny, 'RelTol', 1e-2);
% No usable variance at all: nothing to weight.
[est, w, info] = fusion_blue([1 2], mkcal(diag([NaN 0])));
tc.verifyTrue(isnan(est) && isnan(info.variance));
tc.verifyEqual(w, [0 0]);
end

function cal = fit_errors(E)
% A calibration fitted (covariance mode) from the error columns of E.
names = arrayfun(@(j) char('a' + j - 1), 1 : size(E, 2), 'UniformOutput', false);
cal = fusion_blue_fit(E, names);
end

function test_singular_negative_correlation_has_zero_variance(tc)
% The review's example (item 04; as the Python test): errors e and -e, a singular positive semidefinite
% covariance (40/39 [1 -1; -1 1]); the equal weights cancel the errors: estimate 12, variance 0.
e = repmat([-1 1], 1, 20).';     % units
tol = 1e-12;                     % unitless
[est, w, info] = fusion_blue([10 14], fit_errors([e, -e]));
tc.verifyEqual(est, 12, 'RelTol', tol);
tc.verifyEqual(w, [0.5 0.5], 'AbsTol', tol);
tc.verifyEqual(info.variance, 0, 'AbsTol', tol);
% unequal scales: e and -2 e cancel with weights 2/3 and 1/3
[est, w, info] = fusion_blue([10 13], fit_errors([e, -2 * e]));
tc.verifyEqual(w, [2 1] / 3, 'AbsTol', tol);
tc.verifyEqual(est, 11, 'RelTol', tol);
tc.verifyEqual(info.variance, 0, 'AbsTol', tol);
end

function test_singular_positive_correlation_keeps_a_singleton(tc)
% Errors e and e: every combination has the same variance, the first method wins the tie; errors e and 2 e: the
% zero-variance combination (2, -1) extrapolates, so the non-negative optimum is the first method alone.
e = repmat([-1 1], 1, 20).';
v = var(e);
for k = [1 2]
    [est, w, info] = fusion_blue([10 14], fit_errors([e, k * e]));
    tc.verifyEqual(w, [1 0]);
    tc.verifyEqual(est, 10);
    tc.verifyEqual(info.variance, v, 'RelTol', 1e-12);
end
end

function test_near_singular_perturbation_is_continuous(tc)
% S = [1, -1 + delta; -1 + delta, 1] (units^2): weights (0.5, 0.5), variance delta / 2 -> the singular limit.
for delta = [1e-4 1e-8 1e-12]
    [~, w, info] = fusion_blue([0 0], mkcal([1, -1 + delta; -1 + delta, 1]));
    tc.verifyEqual(w, [0.5 0.5], 'AbsTol', 1e-6);
    tc.verifyEqual(info.variance, delta / 2, 'RelTol', 1e-3, 'AbsTol', 1e-15);
end
[~, w, info] = fusion_blue([0 0], mkcal([1 -1; -1 1]));
tc.verifyEqual(w, [0.5 0.5], 'AbsTol', 1e-12);
tc.verifyEqual(info.variance, 0, 'AbsTol', 1e-12);
end

function test_singular_permutation_missing_methods_and_units(tc)
% A third, independent method (the Python test draws its noise with numpy; here a fixed MATLAB draw, the same
% claims): permuting the methods permutes the weights; a missing value leaves the cancelling pair; the same data
% in other units (x 1000) give the same weights and the scaled estimate and variance.
tol = 1e-12;                     % unitless
e = repmat([-1 1], 1, 100).';    % units: 200 records, enough for the covariance mode
rs = RandStream('mt19937ar', 'Seed', 0);
E = [e, -e, randn(rs, size(e))];
x = [10 14 11];
cal = fit_errors(E);
tc.verifyEqual(cal.mode, 'covariance');
[est, w, info] = fusion_blue(x, cal);
tc.verifyEqual(w, [0.5 0.5 0], 'AbsTol', tol);
tc.verifyEqual(est, 12, 'RelTol', tol);
tc.verifyEqual(info.variance, 0, 'AbsTol', tol);
perm = [3 1 2];
[est_p, w_p] = fusion_blue(x(perm), fusion_blue_fit(E(:, perm), {'c', 'a', 'b'}));
tc.verifyEqual(w_p, w(perm), 'AbsTol', tol);
tc.verifyEqual(est_p, est, 'RelTol', tol);
[est_m, w_m, info_m] = fusion_blue([10 14 NaN], cal);
tc.verifyEqual(w_m, [0.5 0.5 0], 'AbsTol', tol);
tc.verifyEqual(est_m, 12, 'RelTol', tol);
tc.verifyFalse(info_m.used(3));
k = 1000;                        % e.g. s -> ms
[est_k, w_k, info_k] = fusion_blue(k * x, fit_errors(k * E));
tc.verifyEqual(w_k, w, 'AbsTol', tol);
tc.verifyEqual(est_k, k * est, 'RelTol', tol);
tc.verifyEqual(info_k.variance, 0, 'AbsTol', tol * k ^ 2);
end

function test_unusable_variance_is_left_out(tc)
% a, b, c = 100 with variances 25, 25 and an unusable one: c is left out of both the selection and the weights
for bad = [0 NaN Inf -1]
    [est, w, info] = fusion_blue([100 100 100], mkcal(diag([25 25 bad])));
    tc.verifyEqual(est, 100);
    tc.verifyEqual(w, [0.5 0.5 0]);
    tc.verifyEqual(info.present, [true true false]);
    tc.verifyEqual(info.used, [true true false]);
end
end

function test_unusable_variance_does_not_count_for_the_gate(tc)
% with c unusable only two methods are present: the gate (3 methods) does not apply, a 100 off is kept
[est, ~, info] = fusion_blue([0 100 0], mkcal(diag([25 25 0])), gate=40);
tc.verifyEqual(est, 50);
tc.verifyFalse(any(info.gated));
end

function test_nan_bias_or_value_is_not_present(tc)
cal = mkcal(eye(3), [0 NaN NaN]);
cal.bias = {0; NaN; []};         % a JSON list with null (jsondecode gives a cell of mixed types)
[est, ~, info] = fusion_blue([1 2 3], cal);
tc.verifyEqual(est, 1);
tc.verifyEqual(info.present, [true false false]);
[est, w, info] = fusion_blue([NaN NaN NaN], mkcal(eye(3)));
tc.verifyTrue(isnan(est) && ~any(w) && isnan(info.variance));
tc.verifyEmpty(info.events);
end

function test_gate_on_and_off(tc)
cal = mkcal(eye(3));
[off, w_off] = fusion_blue([0 1 100], cal);
tc.verifyEqual(off, 101 / 3, 'RelTol', 1e-12);
tc.verifyTrue(all(w_off > 0));
[on, w_on, info] = fusion_blue([0 1 100], cal, gate=40);
tc.verifyEqual(on, 0.5);
tc.verifyEqual(info.gated, [false false true]);
tc.verifyEqual(w_on(3), 0);
% with fewer methods than gate_min_methods the gate does not apply
[two, ~, info] = fusion_blue([0 1 100], cal, gate=40, gate_min_methods=4);
tc.verifyEqual(two, off);
tc.verifyFalse(any(info.gated));
% the gate is on the bias-corrected estimates: a 100 bias brings c back
[back, ~, info] = fusion_blue([0 1 100], mkcal(eye(3), [0 0 100]), gate=40);
tc.verifyFalse(any(info.gated));
tc.verifyEqual(back, 1 / 3, 'RelTol', 1e-12);
end

function test_all_gated_out_is_not_estimated(tc)
% two pairs 100 apart: every method is more than 40 from the median
[est, w, info] = fusion_blue([0 1 100 101], mkcal(eye(4)), gate=40);
tc.verifyTrue(isnan(est) && ~any(w) && all(info.gated));
tc.verifyEqual(info.events, {'all methods gated out'});
end

function test_vectorised_equals_looped(tc)
s = RandStream('mt19937ar', 'Seed', 7);
A = randn(s, 4);
cal = mkcal(A * A.' + 0.5 * eye(4), randn(s, 1, 4));
X = 10 * randn(s, 300, 4);
X(rand(s, size(X)) < 0.2) = NaN;
X(1 : 17 : end, 3) = X(1 : 17 : end, 3) + 300;      % outliers for the gate
[est, W, info] = fusion_blue(X, cal, gate=40);
tc.verifySize(est, [300 1]);
tc.verifySize(W, size(X));
for i = 1 : size(X, 1)
    [e1, w1, i1] = fusion_blue(X(i, :).', cal, gate=40);   % one observation, as a column
    tc.verifyTrue(isequaln(e1, est(i)) && isequal(w1, W(i, :)));
    tc.verifyEqual(i1.used, info.used(i, :));
    tc.verifyEqual(i1.events, info.events{i});
end
% one method: n observations as an n x 1 column
[e, w] = fusion_blue([1; 2; NaN], mkcal(4));
tc.verifyEqual(e, [1; 2; NaN]);
tc.verifyEqual(w, [1; 1; 0]);
end

function test_values_and_calibration_are_checked(tc)
cal = mkcal(eye(2));
tc.verifyError(@() fusion_blue([1 2 3], cal), 'fusion_blue:values');
bad = cal; bad.cov = 1;
tc.verifyError(@() fusion_blue([1 2], bad), 'fusion_blue:calibration');
bad = cal; bad.method_names = {'a', 'a'};
tc.verifyError(@() fusion_blue([1 2], bad), 'fusion_blue:calibration');
tc.verifyError(@() fusion_blue([1 2], rmfield(cal, 'cov')), 'fusion_blue:calibration');
tc.verifyError(@() fusion_blue([1 2], 42), 'fusion_blue:calibration');
end

% ------------------------------------------------------------------------------------------------- the fit
function E = errors(n, seed)
% Correlated errors of three methods on n records, with missing values and one outlying record.
if nargin < 2, seed = 3; end
s = RandStream('mt19937ar', 'Seed', seed);
common = 6 * randn(s, n, 1);
E = [2 + common + 3 * randn(s, n, 1), -4 + 0.5 * common + 5 * randn(s, n, 1), 1 + 8 * randn(s, n, 1)];
E(1 : 7 : end, 2) = NaN;
E(2, 3) = 200;                   % an outlier, trimmed from the covariance
end

function test_fit_robust_bias_sd_and_trimming(tc)
E = errors(200);
cal = fusion_blue_fit(E, {'a', 'b', 'c'});
for j = 1 : 3
    e = E(isfinite(E(:, j)), j);
    tc.verifyEqual(cal.bias(j), median(e), 'AbsTol', 1e-12);
    tc.verifyEqual(cal.sd(j), 1.4826 * median(abs(e - median(e))), 'AbsTol', 1e-12);
end
full = all(isfinite(E), 2);
keep = full & all(abs(E - cal.bias) <= 3 * cal.sd, 2);
tc.verifyFalse(keep(2));
tc.verifyEqual(cal.n_covariance, sum(keep));
tc.verifyLessThan(cal.n_covariance, sum(full));
tc.verifyEqual(cal.mode, 'covariance');
tc.verifyEqual(cal.cov, cov(E(keep, :)), 'AbsTol', 1e-10);
tc.verifyEqual(cal.n_records, [200, 200 - numel(1 : 7 : 200), 200]);
tc.verifyEqual(cal.n_needed, 60);
% a wider trim keeps the outlier
c = fusion_blue_fit(E, {'a', 'b', 'c'}, trim_sd=100);
tc.verifyEqual(c.n_covariance, sum(full));
end

function test_fit_univariate_fallback(tc)
E = errors(40);                  % 40 records < 10 x 6 entries
cal = fusion_blue_fit(E, {'a', 'b', 'c'});
tc.verifyEqual(cal.mode, 'univariate');
tc.verifyEqual(cal.cov, diag(cal.sd .^ 2));
c = fusion_blue_fit(E, {'a', 'b', 'c'}, min_records_per_entry=1);
tc.verifyEqual(c.mode, 'covariance');
one = fusion_blue_fit(E(:, 1), {'a'});
tc.verifyEqual(one.mode, 'univariate');
tc.verifyEqual(one.cov, one.sd ^ 2);
% one method: a row vector of errors is accepted too
tc.verifyEqual(fusion_blue_fit(E(:, 1).', 'a'), one);
end

function test_fit_sd_floor(tc)
E = [zeros(100, 1), [zeros(99, 1); 1]];      % constant errors: robust SD 0
raw = tc.verifyWarning(@() fusion_blue_fit(E, {'a', 'b'}), 'fusion_blue_fit:zero_sd');
tc.verifyEqual(raw.sd, [0 0]);
tc.verifyEmpty(raw.sd_floor);
floor = 2 / sqrt(6);             % units: the sampling floor of a 2-unit grid
cal = fusion_blue_fit(E, {'a', 'b'}, sd_floor=floor);
tc.verifyEqual(cal.sd, [floor floor]);
tc.verifyEqual(cal.sd_floor, floor);
tc.verifyGreaterThanOrEqual(diag(cal.cov), floor ^ 2);
% an unfloored zero variance is not used by the fusion
one = tc.verifyWarning(@() fusion_blue_fit(E(:, 1), {'a'}), 'fusion_blue_fit:zero_sd');
[est, w] = fusion_blue(3, one);
tc.verifyTrue(isnan(est) && ~any(w));
end

function test_fit_method_without_values(tc)
E = errors(200);
E(:, 3) = NaN;
cal = fusion_blue_fit(E, {'a', 'b', 'c'});
tc.verifyTrue(isnan(cal.bias(3)) && isnan(cal.sd(3)));
tc.verifyEqual(cal.mode, 'univariate');
[est, ~, info] = fusion_blue([1 2 3], cal);
tc.verifyFalse(info.present(3));
tc.verifyTrue(isfinite(est));
end

function test_schema_round_trip(tc)
cal = fusion_blue_fit(errors(200), {'a', 'b', 'c'}, sd_floor=0.5, quantity='qrs_onset', units='ms', ...
    reference='annotator 1', provenance=struct('dataset', 'synthetic', 'split', 'all'));
tc.verifyEqual(cal.provenance, struct('dataset', 'synthetic', 'split', 'all', 'oset_commit', []));
path = write_json(tc, jsonencode(cal));      % plain JSON: NaN written as null
back = fusion_blue_load(path);
tc.verifyEqual(back, cal);
tc.verifyEqual(fusion_blue_load(string(path)), cal);
x = [1 2 NaN; 0 -3 4];
tc.verifyEqual(fusion_blue(x, back), fusion_blue(x, cal));
tc.verifyEqual(fusion_blue_load(cal), cal);
% a method without values: its null bias, sd and cov entries read back as NaN
E = errors(200);
E(:, 3) = NaN;
c = fusion_blue_fit(E, {'a', 'b', 'c'});
tc.verifyEqual(fusion_blue_load(write_json(tc, jsonencode(c))), c);
end

function path = write_json(tc, txt)
% A UTF-8 JSON file in the test's temporary folder.
path = fullfile(tc.TestData.dir, sprintf('cal_%d.json', randi(1e9)));
fid = fopen(path, 'w', 'n', 'UTF-8');
fwrite(fid, unicode2native(txt, 'UTF-8'));
fclose(fid);
end

function test_loader_is_strict(tc)
cal = fusion_blue_fit(errors(200), {'a', 'b', 'c'});
remove = {'<remove the field>'};          % a marker
changes = {
    'mode', remove
    'extra', 1
    'schema_version', 2
    'schema_version', true
    'mode', 'full'
    'units', 3
    'bias', [0 1]
    'sd', [1 -1 1]
    'cov', [1 0.5 0; 0 1 0; 0 0 1]
    'cov', [-1 0 0; 0 1 0; 0 0 1]
    'n_records', [1 2]
    'n_needed', -1
    'trim_sd', 0
    'sd_floor', 'x'
    'provenance', struct('dataset', [])
    'method_names', {'a', 'b', 3}
    };
for i = 1 : size(changes, 1)
    bad = cal;
    if isequal(changes{i, 2}, remove)
        bad = rmfield(bad, changes{i, 1});
    else
        bad.(changes{i, 1}) = changes{i, 2};
    end
    tc.verifyError(@() fusion_blue_load(bad), 'fusion_blue_load:calibration', changes{i, 1});
end
end

function test_loader_univariate_needs_a_diagonal(tc)
cal = fusion_blue_fit(errors(40), {'a', 'b', 'c'});
cal.cov(1, 2) = 1; cal.cov(2, 1) = 1;
tc.verifyError(@() fusion_blue_load(cal), 'fusion_blue_load:calibration');
tc.verifyError(@() fusion_blue_load(write_json(tc, '{not json')), 'fusion_blue_load:calibration');
tc.verifyError(@() fusion_blue_load(42), 'fusion_blue_load:calibration');
end

function test_fit_arguments_are_checked(tc)
E = errors(50);
tc.verifyError(@() fusion_blue_fit(E, {'a', 'b'}), 'fusion_blue_fit:errors');
tc.verifyError(@() fusion_blue_fit(E, {'a', 'a', 'b'}), 'fusion_blue_fit:method_names');
tc.verifyError(@() fusion_blue_fit(E, {'a', 'b', 'c'}, trim_sd=0), 'fusion_blue_fit:trim_sd');
tc.verifyError(@() fusion_blue_fit(E, {'a', 'b', 'c'}, sd_floor=-1), 'fusion_blue_fit:sd_floor');
tc.verifyError(@() fusion_blue_fit(E, {'a', 'b', 'c'}, provenance=struct('who', 'me')), ...
    'fusion_blue_fit:provenance');
end

function test_loader_refuses_nan_covariance_between_usable_methods(tc)
% the fit never writes a NaN covariance between two methods of usable variance: such a calibration is invalid
cal = fusion_blue_fit(errors(200), {'a', 'b', 'c'});
cal.cov(1, 2) = NaN; cal.cov(2, 1) = NaN;
tc.verifyError(@() fusion_blue_load(cal), 'fusion_blue_load:calibration');
% fusion_blue makes the same check on a hand-built calibration
tc.verifyError(@() fusion_blue([1 2 3], cal), 'fusion_blue:calibration');
% the covariances of a method without a usable variance are not checked
tc.verifyEqual(fusion_blue([1 2], mkcal([1 NaN; NaN 0])), 1);
end

% ------------------------------------------------------------------------------------------------- review batch 13
function test_fit_needs_records_for_the_covariance(tc)
% 151: min_records_per_entry must be an integer >= 1; the covariance needs max(need, m + 1) trimmed records
E = errors(200);
for bad = {0, -1, 1.5, true}
    tc.verifyError(@() fusion_blue_fit(E, {'a', 'b', 'c'}, min_records_per_entry=bad{1}), ...
        'fusion_blue_fit:min_records_per_entry');
end
few = [(0 : 4).', ((0 : 4) .^ 2).', -(0 : 4).'];   % 5 < 6 = 1 x 3 x 4 / 2
c = fusion_blue_fit(few, {'a', 'b', 'c'}, min_records_per_entry=1, trim_sd=1e6);
tc.verifyEqual(c.mode, 'univariate');
six = [few; 9 1 2];
cal = fusion_blue_fit(six, {'a', 'b', 'c'}, min_records_per_entry=1, trim_sd=1e6);
tc.verifyEqual(cal.mode, 'covariance');
tc.verifyTrue(all(isfinite(cal.cov(:))));
end

function test_fit_warns_on_zero_robust_sd(tc)
% 152: errors [0 x 8, 1, 1, -1]: robust SD 0, so the method is left out of the fusion; the fit says so
E = [[zeros(8, 1); 1; 1; -1], (0 : 10).' - 5];
cal = tc.verifyWarning(@() fusion_blue_fit(E, {'a', 'b'}), 'fusion_blue_fit:zero_sd');
[~, w, info] = fusion_blue([0 3], cal);
tc.verifyEqual(w, [0 1]);
tc.verifyFalse(info.present(1));
tc.verifyWarningFree(@() fusion_blue_fit(E, {'a', 'b'}, sd_floor=0.5));   % floored: no warning
end

function test_loader_refuses_non_json_literals(tc)
% 153: plain JSON only (jsondecode would read these literals)
txt = jsonencode(fusion_blue_fit(errors(200), {'a', 'b', 'c'}));
for lit = {'NaN', 'Infinity', '-Infinity'}
    bad = strrep(txt, '"trim_sd":3', ['"trim_sd":' lit{1}]);
    tc.assertNotEqual(bad, txt);
    tc.verifyError(@() fusion_blue_load(write_json(tc, bad)), 'fusion_blue_load:calibration');
    try
        fusion_blue_load(write_json(tc, bad));
    catch err
        tc.verifySubstring(err.message, 'plain JSON');
    end
end
% the words inside the strings and the exponents of numbers are not literals
ok = strrep(txt, '"reference":[]', '"reference":"NaN or Infinity, 1e5"');
tc.assertNotEqual(ok, txt);
tc.verifyEqual(fusion_blue_load(write_json(tc, ok)).reference, 'NaN or Infinity, 1e5');
end

function test_loader_finite_trim_and_floor_and_utf8(tc)
ref = ['Dr L' char(233) 'vesque''s marks'];
cal = fusion_blue_fit(errors(200), {'a', 'b', 'c'}, reference=ref);
bad = cal; bad.trim_sd = Inf;
tc.verifyError(@() fusion_blue_load(bad), 'fusion_blue_load:calibration');
bad = cal; bad.sd_floor = NaN;
tc.verifyError(@() fusion_blue_load(bad), 'fusion_blue_load:calibration');
tc.verifyError(@() fusion_blue_fit(errors(50), {'a', 'b', 'c'}, trim_sd=Inf), 'fusion_blue_fit:trim_sd');
tc.verifyError(@() fusion_blue_fit(errors(50), {'a', 'b', 'c'}, sd_floor=NaN), 'fusion_blue_fit:sd_floor');
tc.verifyEqual(fusion_blue_load(write_json(tc, jsonencode(cal))).reference, ref);
end

function test_gate_arguments_are_checked(tc)
% 154
cal = mkcal(eye(3));
for bad = [0 -1 Inf NaN]
    tc.verifyError(@() fusion_blue([0 1 2], cal, gate=bad), 'fusion_blue:gate');
end
tc.verifyError(@() fusion_blue([0 1 2], cal, gate='40'), 'fusion_blue:gate');
tc.verifyError(@() fusion_blue([0 1 2], cal, gate=true), 'fusion_blue:gate');
tc.verifyError(@() fusion_blue([0 1 2], cal, gate=40, gate_min_methods=0), 'fusion_blue:gate_min_methods');
tc.verifyError(@() fusion_blue([0 1 2], cal, gate=40, gate_min_methods=2.5), 'fusion_blue:gate_min_methods');
end

function test_gate_with_two_methods_is_all_or_nothing(tc)
% 154: with gate_min_methods = 2 the median of two is their midpoint: both kept or both gated out
cal = mkcal(eye(2));
[est, ~, info] = fusion_blue([0 100], cal, gate=5, gate_min_methods=2);
tc.verifyTrue(isnan(est) && all(info.gated));
tc.verifyEqual(info.events, {'all methods gated out'});
[est, ~, info] = fusion_blue([0 8], cal, gate=5, gate_min_methods=2);
tc.verifyEqual(est, 4);
tc.verifyFalse(any(info.gated));
end

function test_covariance_invariants(tc)
% 155: symmetry and finiteness also in fusion_blue; positive semidefinite and the mode in the loader
tc.verifyError(@() fusion_blue([1 2], mkcal([4 1; 2 4])), 'fusion_blue:calibration');
cal = fusion_blue_fit(errors(200), {'a', 'b', 'c'});
bad = cal;
bad.cov = [4 10 0; 10 4 0; 0 0 1];         % eigenvalue -6
tc.verifyError(@() fusion_blue_load(bad), 'fusion_blue_load:calibration');
bad = cal;
bad.n_covariance = cal.n_needed - 1;
tc.verifyError(@() fusion_blue_load(bad), 'fusion_blue_load:calibration');
uni = fusion_blue_fit(errors(40), {'a', 'b', 'c'});
uni.n_covariance = 100; uni.n_needed = 60;
tc.verifyError(@() fusion_blue_load(uni), 'fusion_blue_load:calibration');
end

function test_at_most_twelve_methods(tc)
% 157: 2^m - 1 subsets are searched; above 12 methods the call is refused
tc.verifyEqual(fusion_blue(zeros(1, 12), mkcal(eye(12))), 0);
tc.verifyError(@() fusion_blue(zeros(1, 13), mkcal(eye(13))), 'fusion_blue:methods');
end

function test_fit_and_loader_refuse_logicals(tc)
% 167: trim_sd and sd_floor are numbers, not logicals (true would pass as 1), in the fit and in the loader; the
% integer arguments and fields already refuse logicals
cal = fusion_blue_fit(errors(200), {'a', 'b', 'c'});
for arg = {'trim_sd', 'sd_floor'}
    for value = {true, false}
        verify_error_naming(tc, @() fusion_blue_fit(errors(50), {'a', 'b', 'c'}, (arg{1}), value{1}), ...
            ['fusion_blue_fit:' arg{1}], arg{1});
        bad = cal; bad.(arg{1}) = value{1};
        verify_error_naming(tc, @() fusion_blue_load(bad), 'fusion_blue_load:calibration', arg{1});
    end
end
tc.verifyError(@() fusion_blue_fit(errors(50), {'a', 'b', 'c'}, min_records_per_entry=true), ...
    'fusion_blue_fit:min_records_per_entry');
for key = {'n_covariance', 'n_needed'}
    bad = cal; bad.(key{1}) = true;
    verify_error_naming(tc, @() fusion_blue_load(bad), 'fusion_blue_load:calibration', key{1});
end
end

function verify_error_naming(tc, f, id, name)
% f raises the error id, its message naming name (Python: pytest.raises(..., match=name))
try
    f();
    tc.verifyFail(sprintf('no error (%s expected)', id));
catch err
    tc.verifyEqual(err.identifier, id);
    tc.verifySubstring(err.message, name);
end
end
