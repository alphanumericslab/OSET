function v = numbers(x, m, what, who)
% numbers - A list of m numbers or nulls of a BLUE fusion calibration, as a row
%   vector (null is NaN).
%
%   Accepts a numeric vector of m entries (NaN for null, as jsondecode gives a
%   numeric list with nulls) or a cell array of m entries, each [] (null) or a
%   real number (as jsondecode gives a list of mixed types). Logical values are
%   refused, as Python's bool.
%
% Syntax:
%   v = numbers(x, m, what, who)
%
% Inputs:
%   x: The value of the calibration
%   m: Number of entries expected (count)
%   what: Name of the value in the error message
%   who: Name of the calling function, the prefix of the error identifier
%
% Outputs:
%   v: 1 x m double, NaN for null
%
%   Errors: <who>:calibration (not m numbers or null).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

ok = false;
if isnumeric(x) && isreal(x) && numel(x) == m && (isvector(x) || m == 0)
    v = double(x(:).');
    ok = true;
elseif iscell(x) && numel(x) == m
    v = NaN(1, m);
    ok = true;
    for i = 1 : m
        e = x{i};
        if isnumeric(e) && isempty(e)
            continue                     % null
        elseif isnumeric(e) && isreal(e) && isscalar(e)
            v(i) = double(e);
        else
            ok = false;
            break
        end
    end
end
if ~ok
    error([who ':calibration'], 'calibration: %s must be a list of %d numbers or null', what, m);
end
end
