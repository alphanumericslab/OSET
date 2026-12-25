function f = features_12lead_passthrough(f, det, leads)
% features_12lead_passthrough - The features of ecg_features_12lead read from the
%   12-lead detector outputs; a detector not run gives NaN ([] for a label)
%   (MATLAB port of passthrough of the private Python module
%   oset.ecg.features._features_12lead_detections).
%
%   Global features: one value per record; per-lead features: one value per lead
%   of the lead set, the field of the Python key "name[lead]"
%   (matlab.lang.makeValidName: name_lead_). A flag is 1 or 0 (NaN for [] or
%   NaN), a number a double (NaN for []), a label a char vector ([] for [] or
%   NaN).
%
% Syntax:
%   f = features_12lead_passthrough(f, det, leads)
%
% Inputs:
%   f: The feature struct
%   det: Struct of the detector outputs (features_12lead_run_detectors)
%   leads: Cell array of the delineation's leads
%
% Outputs:
%   f: The feature struct with the passed-through features
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

K = features_12lead_constants();
G = K.GLOBAL_PASSTHROUGH;
for i = 1 : size(G, 1)
    if isfield(det, G{i, 1}) && ~isempty(det.(G{i, 1}))
        out = det.(G{i, 1});
        if isfield(out, G{i, 2}), v = out.(G{i, 2}); else, v = []; end
        f.(G{i, 2}) = cast_to(G{i, 3}, v);
    else
        f.(G{i, 2}) = missing_of(G{i, 3});
    end
end
L = K.LEAD_PASSTHROUGH;
for i = 1 : size(L, 1)
    [name, key, kind, lead_set] = L{i, :};
    out_leads = {};
    vals = {};
    if isfield(det, name) && ~isempty(det.(name))
        out = det.(name);
        out_leads = cellfun(@char, cellstr_of(out.leads), 'UniformOutput', false);
        vals = out.(key);
    end
    for k = 1 : numel(leads)
        ld = leads{k};
        if ~isempty(lead_set) && ~any(strcmp(lead_set, ld))
            continue
        end
        j = find(strcmp(out_leads, ld), 1, 'last');     % dict(zip(...)): the last entry of a lead wins
        if isempty(j)
            v = [];
        elseif iscell(vals)
            v = vals{j};
        else
            v = vals(j);
        end
        field = matlab.lang.makeValidName(sprintf('%s[%s]', key, ld));
        if isempty(v)
            f.(field) = missing_of(kind);
        else
            f.(field) = cast_to(kind, v);
        end
    end
end
end

function v = cast_to(kind, v)
switch kind
    case 'flag'
        % 1, 0, or NaN ([] or NaN)
        if isempty(v) || (isnumeric(v) && isnan(v))
            v = NaN;
        elseif ischar(v) || isstring(v)
            v = double(strlength(string(v)) > 0);
        else
            v = double(logical(v));
        end
    case 'number'
        % a double, or NaN for []
        if isempty(v), v = NaN; else, v = double(v); end
    otherwise
        % a char vector, or [] for [] or NaN
        if isempty(v) || (isnumeric(v) && isscalar(v) && isnan(v))
            v = [];
        elseif isstring(v) || ischar(v)
            v = char(v);
        else
            v = num2str(v);
        end
end
end

function v = missing_of(kind)
if strcmp(kind, 'label'), v = []; else, v = NaN; end
end

function c = cellstr_of(x)
if iscell(x)
    c = reshape(x, 1, []);
elseif isstring(x)
    c = reshape(cellstr(x), 1, []);
elseif ischar(x)
    c = {x};
else
    c = {};
end
end
