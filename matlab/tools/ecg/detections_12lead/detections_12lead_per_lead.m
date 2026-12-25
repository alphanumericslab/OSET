function out = detections_12lead_per_lead(leads, values, opts)
% detections_12lead_per_lead - Per-lead output of a detector in the order of the delineated leads.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.per_lead and per_lead_float); not part of the
%   public API.
%
%   The detectors collect their per-lead results only for the leads they
%   could measure (a map from lead name to value). This function lays them
%   out over all delineated leads, in their order: values(lead) for every
%   lead, default where a lead has none (per_lead: flags, labels or structs,
%   as a cell array), or, with as_float, a numeric row with NaN where a lead
%   has none (per_lead_float: numbers).
%
% Syntax:
%   out = detections_12lead_per_lead(leads, values)
%   out = detections_12lead_per_lead(leads, values, default=[])
%   out = detections_12lead_per_lead(leads, values, as_float=true)
%
% Inputs:
%   leads: Cell array of the delineated leads
%   values: containers.Map (lead name -> value) or struct (field = lead name)
%       of the leads that have a value
%   Name-Value options:
%   default: The entry of a lead without a value (default [])
%   as_float: true for a 1 x L double row (NaN where a lead has none; every
%       value converted with double) instead of a cell (default false)
%
% Outputs:
%   out: 1 x L cell array (per_lead), or 1 x L double (as_float)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    leads
    values
    opts.default = []
    opts.as_float (1,1) logical = false
end
leads = cellstr(string(leads));
n = numel(leads);
% Start from the "no value" entry of every lead, then fill the leads that have one.
if opts.as_float
    out = nan(1, n);
else
    out = repmat({opts.default}, 1, n);
end
for i = 1 : n
    [has, val] = lookup(values, leads{i});
    if ~has
        continue
    end
    if opts.as_float
        out(i) = double(val);
    else
        out{i} = val;
    end
end
end

function [has, val] = lookup(values, key)
% lookup - The value of a lead in a containers.Map or a struct (field =
% lead name): has is false, val [] when the lead has none.
val = [];
if isa(values, 'containers.Map')
    has = isKey(values, key);
    if has, val = values(key); end
else
    has = isfield(values, key);
    if has, val = values.(key); end
end
end
