function pc = point_calibration(cal, point, reference)
% point_calibration - The calibration of one fiducial point (the layout of the
%   files of ecg_delineate_fusion_bayes) as a calibration of the generic schema
%   of fusion_blue_fit, its methods in the order of cal.methods.
%
%   The bias and covariance are as stored (a method missing from bias_ms, and an
%   entry that is null or not a number, is NaN), the counts when stored ([]
%   otherwise). trim_sd and sd_floor are not stored in the layout: they are the
%   fit's defaults (3 and 2 / sqrt(6) ms), with which the shipped calibrations
%   were fitted.
%
% Syntax:
%   pc = point_calibration(cal)
%   pc = point_calibration(cal, point, reference)
%
% Inputs:
%   cal: Calibration of the point (fields methods, bias_ms, cov_ms2; optionally
%       sd_ms, mode, n_records, n_covariance, n_needed_for_covariance), as
%       jsondecode reads it: the field of a method is matlab.lang.makeValidName of
%       its name
%   point: Name of the point (the quantity), default []
%   reference: Name of the reference, default []
%
% Outputs:
%   pc: Calibration struct of the schema of fusion_blue_fit (units 'ms')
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

if nargin < 2, point = []; end
if nargin < 3, reference = []; end
trim_sd = 3.0;                   % the defaults of ecg_delineate_fusion_bayes_fit
sd_floor_ms = 2.0 / sqrt(6);
% Method names in the calibration's order; jsondecode stores each under a valid field name.
names = cellstr(cal.methods);
names = names(:).';
fields = cellfun(@matlab.lang.makeValidName, names, 'UniformOutput', false);
sd_ms = struct();
if isfield(cal, 'sd_ms') && isstruct(cal.sd_ms), sd_ms = cal.sd_ms; end
nrec = [];
if isfield(cal, 'n_records'), nrec = cal.n_records; end
% Schema of fusion_blue_fit: per-method bias and sd vectors, the covariance, the counts and the fit settings.
pc = struct('schema_version', 1, 'quantity', point, 'units', 'ms', 'reference', reference);
pc.method_names = names;
pc.bias = cellfun(@(f) number(get_field(cal.bias_ms, f)), fields);
pc.sd = cellfun(@(f) number(get_field(sd_ms, f)), fields);
pc.cov = cov_rows(cal.cov_ms2);
pc.mode = get_field(cal, 'mode');
if isempty(nrec) || ~isstruct(nrec)
    pc.n_records = [];
else
    pc.n_records = cellfun(@(f) get_field(nrec, f), fields, 'UniformOutput', false);
end
pc.n_covariance = get_field(cal, 'n_covariance');
pc.n_needed = get_field(cal, 'n_needed_for_covariance');
pc.trim_sd = trim_sd;
pc.sd_floor = sd_floor_ms;
pc.provenance = struct('dataset', [], 'split', [], 'oset_commit', []);
end

function v = get_field(s, f)
% The field f of the struct s, [] when missing.
v = [];
if isstruct(s) && isfield(s, f), v = s.(f); end
end

function v = number(x)
% A value of the calibration as double; [] (null) or a non-number is NaN.
if (isnumeric(x) || islogical(x)) && isscalar(x)
    v = double(x);
else
    v = NaN;
end
end

function c = cov_rows(c)
% The covariance with every entry a double: a numeric matrix as it is, a cell array of rows (jsondecode gives one
% when an entry is null or the rows are uneven) row by row, each entry that is null or not a number NaN.
if iscell(c)
    for i = 1 : numel(c)
        r = c{i};
        if iscell(r)
            c{i} = cellfun(@number, r(:).');
        else
            c{i} = double(r(:).');
        end
    end
else
    c = double(c);
end
end
