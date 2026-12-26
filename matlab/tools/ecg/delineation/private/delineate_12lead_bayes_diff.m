function d = delineate_12lead_bayes_diff(p, spec)
% delineate_12lead_bayes_diff - The params in which p differs from those the
%   fusion's "ours" was trained with (the defaults plus spec).
%
%   The Bayesian fusion's calibration holds the biases and error covariance of
%   our delineator run with specific params; they apply only when the chain
%   runs with the same params. This function lists the params that differ, so
%   that the caller can fall back to the per-beat median (default fusion) or
%   raise an error (explicit 'bayes') instead of fusing with a
%   calibration that does not describe the current delineator. The delineator
%   settings of both are completed by the defaults of ecg_delineate_avg_beat
%   before the comparison, so a setting given explicitly at its default value
%   is not a difference. The fusion's own keys (fiducial_source,
%   bayes_reference, bayes_calibration, bayes_gate_ms, wavedet) and the wavedet-only keys
%   (wavedet_params, wavedet_slr_leads: the caller's wavedet params never reach
%   the fusion's components) are not compared. Values compare as Python's ==
%   does on the params of the Python version: a cell array or a numeric vector
%   as a list (any orientation), a struct field by field in any order, [] as
%   None.
%
% Syntax:
%   d = delineate_12lead_bayes_diff(p, spec)
%
% Inputs:
%   p: Struct of the full chain params
%   spec: Struct of the params the fusion's "ours" was trained with (from the
%       calibration; the defaults complete it)
%
% Outputs:
%   d: 1 x k cell array of the param names that differ, sorted ({} when none)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): Help: wavedet is one of the fusion's own keys
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Both sides complete: the chain params as run, and the trained ones as the method would run them.
[~, c] = delineate_12lead_defaults();
a = effective(p);
b = effective(delineate_12lead_bayes_method_params(spec));
keys = union(fieldnames(a), fieldnames(b));
skip = [c.bayes_keys, c.wavedet_only_keys, c.uncalibrated_keys];   % keys that do not change the trained delineator
d = {};
for i = 1 : numel(keys)
    k = keys{i};
    if any(strcmp(k, skip))
        continue
    end
    if ~py_equal(get_or_none(a, k), get_or_none(b, k))
        d{end + 1} = k; %#ok<AGROW>
    end
end
d = sort(d);
end

function q = effective(q)
% q with the delineator settings completed by the delineator's defaults (for comparing params).
dd = avg_beat_defaults();
if isfield(q, 'delineator') && isstruct(q.delineator)
    f = fieldnames(q.delineator);
    for i = 1 : numel(f)
        dd.(f{i}) = q.delineator.(f{i});
    end
end
q.delineator = dd;
end

function v = get_or_none(s, k)
% The value of field k of s, or [] (Python None) when s has no such field.
if isfield(s, k), v = s.(k); else, v = []; end
end

function eq = py_equal(a, b)
% Python's a == b for the values of the params (lists in any orientation, dicts in any order, None = []).
%
% Recursive on structs (same field set, equal fields) and cell arrays (same length, equal elements); text compares
% as text only; numbers and logicals compare by value as doubles, so true equals 1 as in Python.
if isstruct(a) || isstruct(b)
    eq = isstruct(a) && isstruct(b) && isscalar(a) && isscalar(b) && ...
        isempty(setxor(fieldnames(a), fieldnames(b)));
    if eq
        f = fieldnames(a);
        for i = 1 : numel(f)
            if ~py_equal(a.(f{i}), b.(f{i}))
                eq = false;
                return
            end
        end
    end
elseif iscell(a) || iscell(b)
    eq = iscell(a) && iscell(b) && numel(a) == numel(b);
    for i = 1 : numel(a) * eq
        if ~py_equal(a{i}, b{i})
            eq = false;
            return
        end
    end
elseif ischar(a) || isstring(a) || ischar(b) || isstring(b)
    eq = (ischar(a) || isstring(a)) && (ischar(b) || isstring(b)) && strcmp(char(a), char(b));
elseif isempty(a) || isempty(b)
    eq = isempty(a) && isempty(b);
else
    eq = numel(a) == numel(b) && all(double(a(:)) == double(b(:)));
end
end
