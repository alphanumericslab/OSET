function v = decode_arg(a)
% decode_arg - Convert a JSON case argument to its MATLAB value.
%
%   Literals: numbers, strings, booleans; null -> []
%   {"value": [...]}               -> row vector (or matrix for nested lists)
%       optional "as_index": true  -> values are 1-based (possibly fractional) sample
%                                     indexes (Python: minus 1, kept float)
%   {"input": name}                -> tests/reference/inputs/<name>.mat (variable 'data')
%       optional "row": r          -> data(r, :)
%       optional "slice": [a, b]   -> data(..., a:b) along the last dimension
%       optional "column": true    -> data(:) (column vector)
%       optional "as_index": true  -> values are 1-based indexes (Python: minus 1)
%       a cell array in 'data'      -> cell (Python: list of arrays)
%   {"range": [a, b]}              -> a:b (1-based; Python: a-1 .. b-1)
%   {"index": [...]}               -> 1-based index row vector
%   {"struct": {...}}              -> struct (Python: dict); numeric vector fields
%                                     are rows; a list of objects is a struct array
%                                     (Python: list of dicts)
%   {"func": "name"}               -> function handle (Python: the name)
%   {"path": "rel/path"}           -> absolute path of tests/reference/inputs/rel/path
%   {"cell": [...]}                -> 1 x n cell array (Python: list)
%   {"special": "inf"|"-inf"|"nan"} -> Inf, -Inf or NaN
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

if ~isstruct(a)
    v = a;
    return
end
if isfield(a, 'value')
    v = a.value;
    if isvector(v) && ~ischar(v)
        v = v(:)';
    end
    if isfield(a, 'column') && a.column
        v = v(:);
    end
elseif isfield(a, 'input')
    p = oset_ref.paths();
    s = load(fullfile(p.inputs, [a.input '.mat']));
    v = s.data;
    if isfield(a, 'row')
        v = v(a.row, :);
    end
    if isfield(a, 'slice')
        idx = a.slice(1) : a.slice(2);
        if isvector(v)
            v = v(idx);
        else
            v = v(:, idx);
        end
    end
    if isfield(a, 'column') && a.column
        v = v(:);
    end
elseif isfield(a, 'range')
    v = a.range(1) : a.range(2);
elseif isfield(a, 'index')
    v = a.index(:)';
elseif isfield(a, 'struct')
    v = rows(a.struct);
elseif isfield(a, 'func')
    v = str2func(a.func);
elseif isfield(a, 'cell')
    v = a.cell;
    if ~iscell(v), v = num2cell(v); end
    v = v(:)';
elseif isfield(a, 'special')
    v = str2double(a.special);
elseif isfield(a, 'path')
    p = oset_ref.paths();
    v = fullfile(p.inputs, a.path);
else
    error('oset_ref:decode', 'Unknown argument encoding');
end
end

function s = rows(s)
% Numeric vector fields as row vectors (jsondecode returns columns), recursively
for k = 1 : numel(s)
    f = fieldnames(s);
    for j = 1 : numel(f)
        v = s(k).(f{j});
        if isstruct(v)
            s(k).(f{j}) = rows(v);
        elseif isnumeric(v) && isvector(v)
            s(k).(f{j}) = v(:)';
        end
    end
end
end
