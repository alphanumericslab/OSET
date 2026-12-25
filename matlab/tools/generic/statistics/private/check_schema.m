function cal = check_schema(cal, who)
% check_schema - Check every field of a BLUE fusion calibration against the
%   schema of fusion_blue_fit, and return it in the MATLAB layout of
%   fusion_blue_fit.
%
%   The checks and their order are those of fusion_blue_load (the first
%   violation is reported). MATLAB reads every JSON number as a double, so an
%   integer field is checked by its value (3.0 is accepted as the integer 3,
%   which Python refuses), and logical values are refused where Python refuses
%   bool.
%
% Syntax:
%   cal = check_schema(cal, who)
%
% Inputs:
%   cal: The calibration (struct; the layout of fusion_blue_fit, or a JSON
%       object as jsondecode reads it)
%   who: Name of the calling function, the prefix of the error identifier
%
% Outputs:
%   cal: The calibration with method_names a 1 x m cell array of char, bias, sd
%       and n_records 1 x m double rows, cov an m x m double matrix (NaN for null)
%       and the text fields as char
%
%   Errors: <who>:calibration (Python: FusionCalibrationError).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); clearer
%       wording of the univariate-calibration error
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

schema_version = 1;              % the version of the calibration schema
psd_rtol = 1e-9;                 % unitless: the most negative eigenvalue, relative to the largest variance
modes = {'covariance', 'univariate'};
keys = {'schema_version', 'quantity', 'units', 'reference', 'method_names', 'bias', 'sd', 'cov', 'mode', ...
    'n_records', 'n_covariance', 'n_needed', 'trim_sd', 'sd_floor', 'provenance'};
provenance_keys = {'dataset', 'split', 'oset_commit'};
id = [who ':calibration'];
[names, bias, S] = runtime_parts(cal, who);
m = size(S, 1);
f = fieldnames(cal).';
if ~isempty(setxor(f, keys))
    error(id, 'calibration: missing keys %s, unknown keys %s', py_list(sort(setdiff(keys, f))), ...
        py_list(sort(setdiff(f, keys))));
end
v = cal.schema_version;
if ~(isnumeric(v) && isscalar(v) && v == schema_version)
    error(id, 'calibration: schema_version %s, this OSET reads %d', py_repr(v), schema_version);
end
for k = {'quantity', 'units', 'reference'}
    if ~is_text_or_null(cal.(k{1}))
        error(id, 'calibration: %s must be a string or null', k{1});
    end
    cal.(k{1}) = text_value(cal.(k{1}));
end
sd = numbers(cal.sd, m, 'sd', who);
if any(sd(isfinite(sd)) < 0)
    error(id, 'calibration: sd must not be negative');
end
d = diag(S);
if any(d(isfinite(d)) < 0)
    error(id, 'calibration: the variances (diagonal of cov) must not be negative');
end
% Positive semidefinite between the methods of usable variance (symmetry and finiteness: runtime_parts).
usable = usable_variance(d);
if any(usable)
    Su = S(usable, usable);
    Su = tril(Su) + tril(Su, -1).';      % the lower triangle, as numpy.linalg.eigvalsh
    if min(eig(Su)) < -psd_rtol * max(diag(Su))
        error(id, 'calibration: cov is not positive semidefinite');
    end
end
mode = cal.mode;
if ~((ischar(mode) && isrow(mode)) || (isstring(mode) && isscalar(mode))) || ~ismember(char(mode), modes)
    error(id, 'calibration: mode %s is not one of [''covariance'', ''univariate'']', py_repr(mode));
end
mode = char(mode);
if strcmp(mode, 'univariate') && any(S(~eye(m)) ~= 0)
    error(id, 'calibration: a univariate calibration must have a diagonal cov');
end
n = counts(cal.n_records, m);
if isempty(n)
    error(id, 'calibration: n_records must be a list of %d non-negative integers', m);
end
for k = {'n_covariance', 'n_needed'}
    x = cal.(k{1});
    if ~(isnumeric(x) && isreal(x) && isscalar(x) && x >= 0 && x == fix(x) && isfinite(x))
        error(id, 'calibration: %s must be a non-negative integer', k{1});
    end
end
% The mode follows from the counts, as fusion_blue_fit chooses it.
if strcmp(mode, 'covariance') ~= (m > 1 && cal.n_covariance >= max(cal.n_needed, m + 1))
    error(id, 'calibration: mode ''%s'' does not follow from n_covariance %d and n_needed %d (%d methods)', ...
        mode, cal.n_covariance, cal.n_needed, m);
end
t = cal.trim_sd;
if ~(isnumeric(t) && isreal(t) && isscalar(t)) || ~(isfinite(t) && t > 0)
    error(id, 'calibration: trim_sd must be a finite positive number');
end
t = cal.sd_floor;
if ~(isnumeric(t) && isempty(t)) && (~(isnumeric(t) && isreal(t) && isscalar(t)) || ~(isfinite(t) && t >= 0))
    error(id, 'calibration: sd_floor must be a finite non-negative number or null');
end
p = cal.provenance;
if ~isstruct(p) || ~isscalar(p) || ~isempty(setxor(fieldnames(p).', provenance_keys)) || ...
        ~all(cellfun(@is_text_or_null, struct2cell(p)))
    error(id, 'calibration: provenance must hold exactly %s, each a string or null', py_list(provenance_keys));
end
for k = provenance_keys
    p.(k{1}) = text_value(p.(k{1}));
end
% The calibration in the layout of fusion_blue_fit.
cal.method_names = names;
cal.bias = bias;
cal.sd = sd;
cal.cov = S;
cal.mode = mode;
cal.n_records = n;
cal.provenance = orderfields(p, provenance_keys);
cal = orderfields(cal, keys);
end

function n = counts(x, m)
% A list of m non-negative integers as a 1 x m double row; [] when it is not one.
n = [];
if iscell(x) && numel(x) == m && all(cellfun(@(e) isnumeric(e) && isreal(e) && isscalar(e), x(:)))
    x = cellfun(@double, x(:).');
end
if isnumeric(x) && isreal(x) && numel(x) == m && isvector(x)
    x = double(x(:).');
    if all(isfinite(x) & x >= 0 & x == fix(x))
        n = x;
    end
end
end

function tf = is_text_or_null(x)
% A string (char row or string scalar) or null ([]).
tf = (isnumeric(x) && isempty(x)) || (ischar(x) && (isrow(x) || isempty(x))) || (isstring(x) && isscalar(x));
end

function x = text_value(x)
% A text value as char ([] for null).
if isstring(x)
    x = char(x);
elseif ischar(x) && isempty(x)
    x = '';
end
end

function s = py_repr(v)
% A value written as Python's repr writes it.
if isnumeric(v) && isempty(v)
    s = 'None';
elseif islogical(v) && isscalar(v)
    s = char(string(v));
    s(1) = upper(s(1));
elseif ischar(v) || (isstring(v) && isscalar(v))
    s = ['''' char(v) ''''];
elseif isnumeric(v) && isscalar(v)
    s = num2str(v, 17);
else
    s = sprintf('<%s>', class(v));
end
end

function s = py_list(c)
% A cell array of names written as a Python list.
s = ['[' strjoin(cellfun(@(x) ['''' x ''''], c(:).', 'UniformOutput', false), ', ') ']'];
end
