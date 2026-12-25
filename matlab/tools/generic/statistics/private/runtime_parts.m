function [names, bias, S] = runtime_parts(cal, who)
% runtime_parts - The method names, bias and covariance of a BLUE fusion
%   calibration: the parts fusion_blue uses, checked.
%
%   The other fields are not needed to fuse and are checked by fusion_blue_load.
%   The covariance is a numeric m x m matrix (NaN for null) or a cell array of m
%   rows (as jsondecode gives a list of lists with nulls or of uneven lengths);
%   it must be symmetric and finite between any two methods of usable variance
%   (check_cov).
%
% Syntax:
%   [names, bias, S] = runtime_parts(cal, who)
%
% Inputs:
%   cal: The calibration (struct)
%   who: Name of the calling function, the prefix of the error identifier
%
% Outputs:
%   names: 1 x m cell array of the method names (char)
%   bias: 1 x m bias (units), NaN for null
%   S: m x m covariance (units^2), NaN for null
%
%   Errors: <who>:calibration (Python: FusionCalibrationError).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

id = [who ':calibration'];
if ~isstruct(cal) || ~isscalar(cal)
    error(id, 'calibration: a dict expected, got %s', class(cal));
end
need = {'method_names', 'bias', 'cov'};
missing = need(~isfield(cal, need));
if ~isempty(missing)
    error(id, 'calibration: missing %s', py_list(missing));
end
names = cal.method_names;
if isstring(names)
    names = cellstr(names);
end
if ~iscell(names) || isempty(names) || ~all(cellfun(@(n) ischar(n) && (isrow(n) || isempty(n)), names(:))) ...
        || numel(unique(names)) ~= numel(names)
    error(id, 'calibration: method_names must be a non-empty list of distinct strings');
end
names = names(:).';
m = numel(names);
bias = numbers(cal.bias, m, 'bias', who);
c = cal.cov;
if isnumeric(c) && isreal(c) && ismatrix(c)
    if size(c, 1) ~= m
        error(id, 'calibration: cov must be %d lists of %d numbers or null', m, m);
    end
    if size(c, 2) ~= m
        error(id, 'calibration: every row of cov must be a list of %d numbers or null', m);
    end
    S = double(c);
elseif iscell(c) && numel(c) == m
    S = zeros(m);
    for i = 1 : m
        S(i, :) = numbers(c{i}, m, 'every row of cov', who);
    end
else
    error(id, 'calibration: cov must be %d lists of %d numbers or null', m, m);
end
check_cov(S, who);
end

function s = py_list(c)
% A cell array of names written as a Python list.
s = ['[' strjoin(cellfun(@(x) ['''' x ''''], c(:).', 'UniformOutput', false), ', ') ']'];
end
