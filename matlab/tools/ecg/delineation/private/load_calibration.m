function cal = load_calibration(calibration, reference)
% load_calibration - The calibration of the Bayesian fusion of the delineators: a
%   struct given by the caller, a JSON file, or the calibration shipped with OSET.
%
%   The shipped calibrations are the JSON files of the Python package,
%   python/src/oset/data/ecg_delineate_fusion_bayes_<reference>.json, found by their
%   path relative to this file and read with jsondecode (once per MATLAB session;
%   a JSON key that is not a valid MATLAB field name is renamed by
%   matlab.lang.makeValidName: the reference '12sl' is the field x12sl, the method
%   'third:C_std8' the field third_C_std8). The layout is checked (schema_version,
%   fs_hz, the fields of every point).
%
% Syntax:
%   cal = load_calibration(calibration, reference)
%
% Inputs:
%   calibration: Calibration struct (the layout of the JSON files), the path of a
%       JSON file, or [] for the shipped calibration of reference
%   reference: '12sl' or 'cardiologists' (used when calibration is [])
%
% Outputs:
%   cal: The calibration struct (fields schema_version, fs_hz, references, ...)
%
%   Errors: ecg_delineate_fusion_bayes:reference (an unknown reference without a
%   calibration), ecg_delineate_fusion_bayes:calibration (a malformed layout).
%
% References:
%   See ecg_delineate_fusion_bayes.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

persistent cache
if isempty(cache)
    cache = containers.Map();
end
% the shipped calibration files of oset/data, by reference (see python/src/oset/data/README.md)
shipped = struct('x12sl', 'ecg_delineate_fusion_bayes_12sl.json', ...
    'cardiologists', 'ecg_delineate_fusion_bayes_cardiologists.json');
% A struct given by the caller is checked and used as is (not cached).
if isstruct(calibration)
    check_schema(calibration, '(dict)');
    cal = calibration;
    return
end
ref = matlab.lang.makeValidName(char(reference));
if isempty(calibration) && ~isfield(shipped, ref)
    error('ecg_delineate_fusion_bayes:reference', ...
        'reference: ''%s'' is not one of [''12sl'', ''cardiologists''] (or give a calibration)', char(reference));
end
if isempty(calibration)
    key = shipped.(ref);
    if ~isKey(cache, key)
        % python/src/oset/data of the repository, from matlab/tools/ecg/delineation/private
        here = fileparts(mfilename('fullpath'));
        file = fullfile(here, '..', '..', '..', '..', '..', 'python', 'src', 'oset', 'data', key);
        c = jsondecode(fileread(file));   % read once per MATLAB session
        check_schema(c, key);
        cache(key) = c;
    end
else
    key = char(calibration);
    if ~isKey(cache, key)
        c = jsondecode(fileread(key));
        check_schema(c, key);
        cache(key) = c;
    end
end
cal = cache(key);
end

function check_schema(cal, where)
% check_schema - Refuse a calibration whose layout this port does not read:
%   a scalar struct with a 'references' struct, schema_version 1, a positive
%   fs_hz, and bias_ms, cov_ms2 and methods for every point; where names the
%   source in the error message.
schema_version = 1;              % the version of the calibration layout this port reads
if ~isstruct(cal) || ~isscalar(cal) || ~isfield(cal, 'references') || ~isstruct(cal.references)
    error('ecg_delineate_fusion_bayes:calibration', 'calibration %s: no ''references'' dict', where);
end
v = [];
if isfield(cal, 'schema_version'), v = cal.schema_version; end
if ~(isnumeric(v) && isscalar(v) && v == schema_version)
    error('ecg_delineate_fusion_bayes:calibration', 'calibration %s: schema_version %s, this OSET reads %d', ...
        where, disp_value(v), schema_version);
end
% The sampling frequency of the training records is required: without it the fs check could not be made.
fs_hz = [];
if isfield(cal, 'fs_hz'), fs_hz = cal.fs_hz; end
if islogical(fs_hz) || ~(isnumeric(fs_hz) && isscalar(fs_hz) && fs_hz > 0)
    error('ecg_delineate_fusion_bayes:calibration', ...
        'calibration %s: fs_hz %s is not a positive sampling frequency (Hz)', where, disp_value(fs_hz));
end
refs = fieldnames(cal.references);
for i = 1 : numel(refs)
    c = cal.references.(refs{i});
    if ~isfield(c, 'points') || isempty(c.points), continue; end
    pts = fieldnames(c.points);
    for j = 1 : numel(pts)
        missing = setdiff({'bias_ms', 'cov_ms2', 'methods'}, fieldnames(c.points.(pts{j})));
        if ~isempty(missing)
            error('ecg_delineate_fusion_bayes:calibration', 'calibration %s: reference ''%s'', point ''%s'': missing %s', ...
                where, refs{i}, pts{j}, strjoin(missing, ', '));
        end
    end
end
end

function s = disp_value(v)
% disp_value - Text of a calibration value in an error message, written as
%   Python writes it (None for empty, quoted strings), so that both languages
%   give the same message.
if isempty(v)
    s = 'None';
elseif ischar(v) || isstring(v)
    s = ['''' char(v) ''''];
else
    s = num2str(v);
end
end
