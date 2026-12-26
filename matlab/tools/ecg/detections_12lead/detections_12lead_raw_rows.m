function rows = detections_12lead_raw_rows(ecg, leads, lead_names)
% detections_12lead_raw_rows - Rows of the recorded ECG for the leads of a delineation, in their order, NaN runs interpolated.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.raw_rows); not part of the public API.
%
%   The detectors that measure the recorded signal (pace spikes, signal
%   quality) need it lead by lead, aligned with the delineation. ecg is the
%   array given to ecg_delineate_12lead (leads x samples, uV). With
%   lead_names (the names given with it, standardized by
%   detections_12lead_lead_name) the rows are selected by name, so a lead the
%   delineation left out (all NaN or flat) is skipped; without them ecg must
%   have one row per delineated lead, in the delineation's order. Every run
%   of NaN samples, of any length, is then linearly interpolated over the
%   finite samples, as ecg_delineate_12lead does (a NaN would spread through
%   every filter); a run at either end takes the nearest finite value, and
%   an Inf sample is treated as missing too.
%
% Syntax:
%   rows = detections_12lead_raw_rows(ecg, leads)
%   rows = detections_12lead_raw_rows(ecg, leads, lead_names)
%
% Inputs:
%   ecg: The recorded ECG, leads x samples (uV); a vector is one lead, and
%       samples x leads is accepted when its column count (and not its row
%       count) is the number of lead names (of leads without lead_names), as
%       ecg_delineate_12lead accepts it
%   leads: Cell array of the delineated leads (the delineation's leads)
%   lead_names: Cell or string array of the names of the rows of ecg, or []
%       (default: the rows are the delineated leads, in order)
%
% Outputs:
%   rows: numel(leads) x samples, the recorded ECG of the delineated leads
%       (uV); a lead entirely NaN stays NaN; with repeated lead names, the
%       first row of a name is used
%
%   Errors: detections_12lead_raw_rows:input, when ecg does not have one row
%   per delineated lead (without lead_names), one row per lead name, or a
%   delineated lead is not among the lead names.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): Unchanged here; the Python version now accepts a samples x
%       leads array by the same rule
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3
    lead_names = [];
end
x = double(ecg);
if isvector(x)
    x = x(:).';
end
leads = cellstr(string(leads));
% Map the given rows to the delineated leads: by name when names are given, else by position.
if isempty(lead_names)
    if size(x, 1) ~= numel(leads) && size(x, 2) == numel(leads)
        x = x.';                                 % samples x leads
    end
    if size(x, 1) ~= numel(leads)
        error('detections_12lead_raw_rows:input', 'ecg has %d rows for %d delineated leads: give lead_names', ...
            size(x, 1), numel(leads));
    end
    rows = x;
else
    names = detections_12lead_lead_name(lead_names);
    if size(x, 1) ~= numel(names) && size(x, 2) == numel(names)
        x = x.';                                 % samples x leads
    end
    if numel(names) ~= size(x, 1)
        error('detections_12lead_raw_rows:input', '%d signals for %d lead names', size(x, 1), numel(names));
    end
    missing = leads(~ismember(leads, names));
    if ~isempty(missing)
        error('detections_12lead_raw_rows:input', 'leads [%s] of the delineation are not in lead_names', ...
            strjoin(strcat('''', missing, ''''), ', '));
    end
    [~, k] = ismember(leads, names);             % the first row of each name, as list.index
    rows = x(k, :);
end
% missing samples: every NaN run, of any length, linearly interpolated over the finite ones
idx = 0 : size(rows, 2) - 1;
for i = 1 : size(rows, 1)
    finite = isfinite(rows(i, :));
    if any(finite) && ~all(finite)
        rows(i, :) = np_interp(idx, idx(finite), rows(i, finite));
    end
end
end
