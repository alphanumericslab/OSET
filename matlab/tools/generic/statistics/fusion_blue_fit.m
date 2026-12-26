function calibration = fusion_blue_fit(errors, method_names, opts)
% fusion_blue_fit - Calibration of the BLUE fusion (fusion_blue) of several
%   methods' estimates of one quantity, from their training errors: robust bias
%   and SD of each method and the error covariance between the methods.
%
%   The errors e_k = x_k - reference of every method k on every training record
%   are given as a records x methods matrix (NaN where a method has no estimate).
%   The fit uses robust estimators (the median and the scaled median absolute
%   deviation, MAD):
%   1. Bias and SD of each method, over the records where it gives a value (its
%      own records): the bias is the median of the errors, the SD the median
%      absolute deviation scaled by 1.4826 (the consistent estimate of a Gaussian
%      SD, 1 / Phi^-1(3/4)). With sd_floor given, every SD is at least sd_floor
%      (for instance the quantization floor of a reference sampled on a grid: a
%      robust SD of 0, when most errors are equal, would make the covariance
%      singular). Without a floor, a method of robust SD 0 has variance 0 in
%      univariate mode, which fusion_blue cannot weight: it is left out of the
%      fusion although it may be the best method (a warning says so; set
%      sd_floor).
%   2. Trimming: the covariance uses the complete records (every method gives a
%      value) whose errors all lie within trim_sd SDs of their biases (a method of
%      SD 0 trims nothing).
%   3. Covariance: the sample covariance (n - 1 normalization, as numpy.cov) of
%      the trimmed complete records, its diagonal floored at sd_floor^2 when
%      sd_floor is given ("covariance" mode). It needs at least
%      min_records_per_entry records per free entry of the m x m symmetric matrix
%      (min_records_per_entry * m (m + 1) / 2 records, and never fewer than
%      m + 1); with fewer, or with one method, the covariance is diagonal with the
%      robust variances of step 1 ("univariate" mode). The trimmed covariance is
%      centered on the mean of the kept errors (the bias is their median) and is
%      slightly biased low by the trimming: for Gaussian errors of variance 4,
%      trim_sd 3 gives about 3.89 (a normal truncated at 3 SD keeps 97.3 % of its
%      variance).
%
%   The bias of a method and its SD (step 1) come from its own records, while
%   the covariance (step 3) comes from the trimmed complete records: the two use
%   different record sets, and in covariance mode sd is not the square root of
%   the diagonal of cov (fusion_blue weights with cov).
%
%   The result is a calibration of one quantity in the schema below, aggregate
%   values only (no training record is kept), ready for fusion_blue and for
%   jsonencode (plain JSON: jsonencode writes NaN as null); fusion_blue_load
%   reads it back and checks it. jsonencode writes [] (null) as [] and a list of
%   one number as the number, which the Python fusion_blue_load refuses: a file
%   for Python needs null there and lists of one element.
%
%   The schema (version 1): schema_version 1; quantity, units, reference (free
%   text naming who or what the errors are measured against): char or [];
%   method_names (1 x m cell array); bias, sd (1 x m), cov (m x m): numbers, NaN
%   (JSON null) where a method has no training value; mode ('covariance' or
%   'univariate'); n_records (1 x m counts), n_covariance (the trimmed complete
%   records), n_needed (the records needed for the covariance mode): counts;
%   trim_sd; sd_floor ([] when not floored); provenance: struct with the fields
%   dataset, split and oset_commit, char or [] each.
%
% Syntax:
%   calibration = fusion_blue_fit(errors, method_names)
%   calibration = fusion_blue_fit(errors, method_names, Name=Value)
%
% Inputs:
%   errors: Records x methods matrix of the errors of each method against the
%       reference (units of the quantity), NaN where a method has no estimate; one
%       column per method of method_names, in order (with one method, a vector in
%       any orientation)
%   method_names: Cell array (or string array) of the methods, distinct, in the
%       order of the columns
%   Name-Value options:
%   trim_sd: Records with an error farther than this many SDs from its method's
%       bias are left out of the covariance (unitless, in robust SDs; finite and
%       > 0). Default 3
%   sd_floor: Floor of every SD and of the variances of the covariance (units of
%       the quantity; finite and >= 0). Default []: no floor (a method of robust
%       SD 0 is then left out of the fusion, with a warning)
%   min_records_per_entry: Fewest trimmed complete records (count, an integer
%       >= 1) per free entry of the covariance, m (m + 1) / 2 for m methods; below
%       it (or below m + 1 records) the covariance is diagonal ("univariate").
%       Default 10
%   quantity, units, reference: Text stored in the calibration: what is fused,
%       its units, and who or what the errors are measured against. Default []
%   provenance: Struct with any of the fields dataset, split and oset_commit
%       (text or [] each; missing fields are []), stored in the calibration.
%       Default []
%
% Outputs:
%   calibration: The calibration struct of the schema above (values at full
%       precision, NaN where not estimable).
%
%   Errors (Python: ValueError): fusion_blue_fit:errors (not a records x methods
%   matrix), fusion_blue_fit:method_names (not distinct strings),
%   fusion_blue_fit:trim_sd, fusion_blue_fit:sd_floor,
%   fusion_blue_fit:min_records_per_entry, fusion_blue_fit:provenance (a bad
%   value). Warning (Python: UserWarning): fusion_blue_fit:zero_sd (a robust SD
%   of 0 without a floor).
%
% References:
%   Aitken AC. On least squares and linear combination of observations. Proc R Soc
%   Edinb 1936;55:42-48. doi:10.1017/S0370164600014346
%   Lyons L, Gibaut D, Clifford P. How to combine correlated estimates of a single
%   physical quantity. Nucl Instrum Methods Phys Res A 1988;270(1):110-117.
%   doi:10.1016/0168-9002(88)90018-6
%   Rousseeuw PJ, Croux C. Alternatives to the median absolute deviation. J Am Stat
%   Assoc 1993;88(424):1273-1283. doi:10.1080/01621459.1993.10476408 (the MAD and
%   its consistency factor 1.4826 for the Gaussian SD)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); trim_sd and
%       sd_floor refuse a logical (true passed as 1), as fusion_blue_load does
%   2026: Python fixed to accept a vector in any orientation for one method,
%       as here; results unchanged here.
%   2026 (v5.1.0): Help: the robust estimators are named at first use; "has no
%       estimate" for a missing value.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    errors
    method_names
    opts.trim_sd = 3.0
    opts.sd_floor = []
    opts.min_records_per_entry = 10
    opts.quantity = []
    opts.units = []
    opts.reference = []
    opts.provenance = []
end
mad_to_sd = 1.4826;              % the consistency factor of the MAD for a Gaussian SD (1 / Phi^-1(3/4))
schema_version = 1;
provenance_keys = {'dataset', 'split', 'oset_commit'};
names = method_names;
if isstring(names) || ischar(names)
    names = cellstr(names);
end
if ~iscell(names)
    names = {names};
end
names = names(:).';
m = numel(names);
E = double(errors);
if m == 1 && isvector(E)
    E = E(:);                    % one method: a vector in any orientation
end
if ~ismatrix(E) || size(E, 2) ~= m || m == 0
    error('fusion_blue_fit:errors', 'errors: a records x methods matrix with %d columns expected, got shape %s', ...
        m, ['(' strjoin(arrayfun(@num2str, size(E), 'UniformOutput', false), ', ') ')']);
end
if ~all(cellfun(@(n) ischar(n) && (isrow(n) || isempty(n)), names)) || numel(unique(names)) ~= m
    error('fusion_blue_fit:method_names', 'method_names: distinct strings expected');
end
% numbers, not logicals (true would pass as 1), as fusion_blue_load reads them
t = opts.trim_sd;
if ~(isnumeric(t) && isreal(t) && isscalar(t)) || ~(isfinite(t) && t > 0)
    error('fusion_blue_fit:trim_sd', 'trim_sd: %s is not a finite positive number', repr(t));
end
trim_sd = double(t);
sd_floor = opts.sd_floor;
if ~(isnumeric(sd_floor) && isempty(sd_floor)) && (~(isnumeric(sd_floor) && ...
        isreal(sd_floor) && isscalar(sd_floor)) || ~(isfinite(sd_floor) && sd_floor >= 0))
    error('fusion_blue_fit:sd_floor', 'sd_floor: %s is not a finite non-negative number or None', repr(sd_floor));
end
sd_floor = double(sd_floor);
k = opts.min_records_per_entry;
if ~(isnumeric(k) && isreal(k) && isscalar(k) && isfinite(k) && k == fix(k)) || k < 1
    error('fusion_blue_fit:min_records_per_entry', 'min_records_per_entry: %s is not an integer >= 1', repr(k));
end
prov = cell2struct(cell(numel(provenance_keys), 1), provenance_keys, 1);
p = opts.provenance;
if ~(isnumeric(p) && isempty(p))
    if ~isstruct(p) || ~isscalar(p) || ~all(ismember(fieldnames(p), provenance_keys))
        error('fusion_blue_fit:provenance', 'provenance: only the keys [''dataset'', ''split'', ''oset_commit'']');
    end
    f = fieldnames(p);
    for i = 1 : numel(f)
        prov.(f{i}) = p.(f{i});
    end
end
% Step 1: robust bias (median) and SD (1.4826 MAD) of each method over its own records, the SD floored.
bias = NaN(1, m); sd = NaN(1, m);
for j = 1 : m
    e = E(isfinite(E(:, j)), j);
    if isempty(e), continue; end
    bias(j) = np_median(e);
    sd(j) = mad_to_sd * np_median(abs(e - bias(j)));
    if ~isempty(sd_floor)
        sd(j) = max(sd(j), sd_floor);
    end
end
% A robust SD of 0 (most errors equal, no floor) gives a variance the fusion cannot weight.
for j = find(sd == 0)
    warning('fusion_blue_fit:zero_sd', 'method %s: robust SD 0; it will be left out of the fusion; set sd_floor', ...
        names{j});
end
% Step 2: the complete records, without those beyond trim_sd SDs (an SD of 0 or NaN trims nothing).
full = all(isfinite(E), 2);
lim = trim_sd * sd;
lim(~(sd > 0)) = Inf;
keep = full & all(abs(E - bias) <= lim, 2);
% Step 3: the full covariance only with enough records per free entry (m (m + 1) / 2), and at least m + 1 (a
% sample covariance of fewer records is singular or undefined); otherwise diagonal.
need = k * m * (m + 1) / 2;      % an integer: m (m + 1) is even
if sum(keep) >= max(need, m + 1) && m > 1
    S = np_cov(E(keep, :));
    if ~isempty(sd_floor)
        S(1 : m + 1 : end) = max(diag(S), sd_floor ^ 2);
    end
    mode = 'covariance';
else
    S = diag(sd .^ 2);
    mode = 'univariate';
end
calibration = struct('schema_version', schema_version, 'quantity', text(opts.quantity), ...
    'units', text(opts.units), 'reference', text(opts.reference));
calibration.method_names = names;
calibration.bias = json_number(bias);
calibration.sd = json_number(sd);
calibration.cov = json_number(S);
calibration.mode = mode;
calibration.n_records = sum(isfinite(E), 1);
calibration.n_covariance = sum(keep);
calibration.n_needed = need;
calibration.trim_sd = trim_sd;
calibration.sd_floor = sd_floor;
calibration.provenance = prov;
end

function C = np_cov(X)
% Sample covariance of the rows of X (records x methods) as numpy.cov computes it: the means accumulated record by
% record, then (Xc' Xc) times 1 / (n - 1).
n = size(X, 1);
mu = zeros(1, size(X, 2));
for i = 1 : n
    mu = mu + X(i, :);
end
mu = mu / n;
Xc = X - mu;
C = (Xc.' * Xc) * (1 / (n - 1));
end

function v = json_number(v)
% Values of the calibration: NaN (JSON null) where not finite (plain JSON has no NaN or Inf).
v(~isfinite(v)) = NaN;
end

function x = text(x)
% A text value as char ([] for none).
if isstring(x) && isscalar(x)
    x = char(x);
end
end

function s = repr(v)
% A value written as Python's repr writes it.
if isnumeric(v) && isempty(v)
    s = 'None';
elseif ischar(v) || (isstring(v) && isscalar(v))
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
