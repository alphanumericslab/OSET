function f = features_12lead_serial_features(f, priors, pick, thresholds)
% features_12lead_serial_features - STJ_prior_uV, Jpoint_dynamic, PTa_transient
%   and P_configuration_change of ecg_features_12lead from the features of
%   earlier ECGs of the same patient (oldest first); NaN without them (MATLAB
%   port of serial_features of the private Python module
%   oset.ecg.features._features_12lead_detections).
%
%   STJ_prior_uV is read from the earliest or the latest earlier ECG (pick); a
%   change is the range (largest minus smallest value) of a feature over the
%   earlier ECGs and this one, NaN when one of them lacks it, compared with its
%   threshold (no default: NaN without it). The flags over several leads combine
%   by three-valued (Kleene) "or": 1 if one part holds, 0 if every part is 0, NaN
%   otherwise.
%
% Syntax:
%   f = features_12lead_serial_features(f, priors, pick, thresholds)
%
% Inputs:
%   f: The feature struct of this ECG
%   priors: The feature structs of the earlier ECGs, oldest first (cell array of
%       structs, a struct array, or [] for none)
%   pick: 'earliest' or 'latest'
%   thresholds: Struct with jpoint, pta, p_amp (uV) and p_dur (ms); [] for a
%       threshold not given
%
% Outputs:
%   f: The feature struct with the serial features
%
%   Errors: ecg_features_12lead:input (pick is not 'earliest' or 'latest').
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
if ~any(strcmp(pick, K.PICKS))
    error('ecg_features_12lead:input', 'prior_pick: ''%s'' is not one of (''earliest'', ''latest'')', pick);
end
% The prior that STJ_prior reads (the earliest or the latest); the changes are ranges over all of them.
if iscell(priors)
    priors = reshape(priors, 1, []);
elseif isstruct(priors)
    priors = reshape(num2cell(priors), 1, []);
else
    priors = {};
end
have = ~isempty(priors);
for i = 1 : numel(K.STJ_PRIOR_LEADS)
    key = sprintf('STJ_uV[%s]', K.STJ_PRIOR_LEADS{i});
    out = matlab.lang.makeValidName(sprintf('STJ_prior_uV[%s]', K.STJ_PRIOR_LEADS{i}));
    if have
        if strcmp(pick, 'earliest'), prior = priors{1}; else, prior = priors{end}; end
        f.(out) = number(get_key(prior, key));
    else
        f.(out) = NaN;
    end
end
% A change is the range of a feature over the earlier ECGs and this one, compared with its threshold.
for i = 1 : numel(K.STANDARD_LEADS)
    ld = K.STANDARD_LEADS{i};
    out = matlab.lang.makeValidName(sprintf('Jpoint_dynamic[%s]', ld));
    if have
        f.(out) = at_least(range_of(f, priors, sprintf('STJ_uV[%s]', ld)), thresholds.jpoint);
    else
        f.(out) = NaN;
    end
end
if ~have
    f.PTa_transient = NaN;
    f.P_configuration_change = NaN;
    return
end
parts = zeros(1, numel(K.STANDARD_LEADS));
for i = 1 : numel(K.STANDARD_LEADS)
    parts(i) = at_least(range_of(f, priors, sprintf('PTa_shift_uV[%s]', K.STANDARD_LEADS{i})), thresholds.pta);
end
f.PTa_transient = kleene_any(parts);
% A P configuration change: a change of the P amplitude or of the P duration in any lead.
parts = zeros(1, 0);
for i = 1 : numel(K.STANDARD_LEADS)
    ld = K.STANDARD_LEADS{i};
    parts(end + 1) = at_least(range_of(f, priors, sprintf('P_amp_uV[%s]', ld)), thresholds.p_amp); %#ok<AGROW>
    parts(end + 1) = at_least(range_of(f, priors, sprintf('P_lead_dur_ms[%s]', ld)), thresholds.p_dur); %#ok<AGROW>
end
f.P_configuration_change = kleene_any(parts);
end

function v = get_key(s, key)
% The value of the Python key in a feature struct ([] when it is not there).
field = matlab.lang.makeValidName(key);
if isstruct(s) && isfield(s, field), v = s.(field); else, v = []; end
end

function v = number(v)
% A double, or NaN for [] (Python None).
if isempty(v), v = NaN; else, v = double(v); end
end

function r = range_of(f, priors, key)
% Largest minus smallest value of key over the earlier ECGs and this one; NaN when one lacks it.
vals = zeros(1, numel(priors) + 1);
for i = 1 : numel(priors)
    vals(i) = number(get_key(priors{i}, key));
end
vals(end) = number(get_key(f, key));
if any(~isfinite(vals))
    r = NaN;
else
    r = max(vals) - min(vals);
end
end

function v = at_least(change, th)
% 1 when the change is at least th, 0 below; NaN without the change or the threshold (no default).
if isempty(th) || ~isfinite(change)
    v = NaN;
else
    v = double(change >= th);
end
end

function v = kleene_any(parts)
% Kleene "or": 1 if one holds, 0 if none can, else NaN.
if any(parts == 1)
    v = 1.0;
elseif all(parts == 0)
    v = 0.0;
else
    v = NaN;
end
end
