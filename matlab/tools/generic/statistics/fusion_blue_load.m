function cal = fusion_blue_load(calibration)
% fusion_blue_load - Read and check a calibration of the BLUE fusion
%   (fusion_blue): a struct or a JSON file, checked strictly against the schema
%   of fusion_blue_fit.
%
%   The check is strict:
%   - exactly the fields of the schema (no missing, no unknown field),
%     schema_version 1, m distinct method names;
%   - bias and sd of m numbers or null, sd non-negative;
%   - an m x m covariance, symmetric (within a relative 1e-9, for the rounding of
%     a sample covariance), with non-negative variances, finite between any two
%     methods of usable variance (finite and > 0), positive semidefinite between
%     them (smallest eigenvalue >= -1e-9 x the largest variance) and, in
%     "univariate" mode, with zero off-diagonal entries;
%   - non-negative integer counts, with the mode that follows from them
%     ("covariance" exactly when there are at least 2 methods and n_covariance >=
%     max(n_needed, m + 1));
%   - trim_sd finite and > 0, sd_floor finite and >= 0 or null, and a provenance
%     field with exactly the three entries dataset, split and oset_commit (text
%     or null each).
%
%   A file must be plain JSON (UTF-8; the non-standard NaN and Infinity literals,
%   which jsondecode would accept, are refused: null stands for a value that could
%   not be estimated). A calibration that fails raises fusion_blue_load:calibration
%   naming the first violation. MATLAB reads every JSON number as a double: an
%   integer field is checked by its value (3.0 counts as the integer 3), and a
%   list of one number cannot be told from the number.
%
% Syntax:
%   cal = fusion_blue_load(calibration)
%
% Inputs:
%   calibration: The calibration (the struct returned by fusion_blue_fit) or the
%       path of its JSON file (char or string)
%
% Outputs:
%   cal: The calibration, checked against the schema, in the layout of
%       fusion_blue_fit (method_names a 1 x m cell array, bias, sd and n_records
%       1 x m rows, cov an m x m matrix, NaN for null, text fields as char)
%
%   Errors: fusion_blue_load:calibration (Python: FusionCalibrationError) when it
%   does not follow the schema, and also when the file is not plain JSON.
%
% References:
%   See fusion_blue_fit (the schema).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): Help: the provenance field is described by its three entries.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

id = 'fusion_blue_load:calibration';
if isstruct(calibration)
    cal = calibration;
elseif (ischar(calibration) && isrow(calibration)) || (isstring(calibration) && isscalar(calibration))
    path = char(calibration);
    txt = fileread(path, 'Encoding', 'UTF-8');
    % jsondecode accepts the NaN and Infinity literals: the words outside the strings are checked first.
    bad = first_bad_word(txt);
    if any(strcmp(bad, {'NaN', 'Infinity', '-Infinity'}))
        error(id, 'calibration: the literal %s is not plain JSON (use null)', bad);
    elseif ~isempty(bad)
        error(id, 'calibration %s: not valid JSON (unexpected %s)', path, bad);
    end
    try
        cal = jsondecode(txt);
    catch err
        error(id, 'calibration %s: not valid JSON (%s)', path, err.message);
    end
else
    error(id, 'calibration: a dict or a JSON path expected, got %s', class(calibration));
end
cal = check_schema(cal, 'fusion_blue_load');
end

function w = first_bad_word(txt)
% The first bare word of a JSON text, outside its strings, other than true, false and null ('' when none).
w = '';
txt = regexprep(txt, '"(?:[^"\\]|\\.)*"', '""');
words = regexp(txt, '(?<![\w.])-?[A-Za-z]\w*', 'match');
words = words(~ismember(words, {'true', 'false', 'null'}));
if ~isempty(words)
    w = words{1};
end
end
