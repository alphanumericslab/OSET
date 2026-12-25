function cases = load_cases(varargin)
% load_cases - Read the shared parity cases (tests/reference/cases/*.json).
%
% Syntax: cases = oset_ref.load_cases()            % all functions
%         cases = oset_ref.load_cases(func_names)  % selected functions (cellstr)
%
% Output: struct array with fields: id, func, matlab, name, args (cell),
%   outputs (struct array: name, compare, rtol, atol), expect_error, random
%   (rng seed, or [] for deterministic cases)
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

root = oset_ref.paths();
files = dir(fullfile(root.cases, '*.json'));
cases = struct('id', {}, 'func', {}, 'matlab', {}, 'name', {}, 'args', {}, ...
    'outputs', {}, 'expect_error', {}, 'random', {});
for k = 1 : numel(files)
    spec = jsondecode(fileread(fullfile(files(k).folder, files(k).name)));
    if nargin > 0 && ~isempty(varargin{1}) && ~any(strcmp(spec.function, varargin{1}))
        continue
    end
    fname = spec.function;
    if isfield(spec, 'matlab'), fname = spec.matlab; end
    cs = as_cell(spec.cases);
    for j = 1 : numel(cs)
        c = cs{j};
        e.id = [spec.function '/' c.name];
        e.func = spec.function;
        e.matlab = fname;
        e.name = c.name;
        e.args = as_cell(c.args);
        outs = as_cell(c.outputs);
        o = struct('name', {}, 'compare', {}, 'rtol', {}, 'atol', {});
        for i = 1 : numel(outs)
            o(i).name = outs{i}.name;
            o(i).compare = get_field(outs{i}, 'compare', 'close');
            o(i).rtol = get_field(outs{i}, 'rtol', 1e-10);
            o(i).atol = get_field(outs{i}, 'atol', 0);
        end
        e.outputs = o;
        e.expect_error = get_field(c, 'expect_error', false);
        e.random = get_field(c, 'random', []);
        cases(end + 1) = e; %#ok<AGROW>
    end
end
end

function c = as_cell(x)
if iscell(x)
    c = x(:)';
elseif isstruct(x)
    c = num2cell(x(:)');
elseif ischar(x)
    c = {x};
else
    c = num2cell(x(:)');
end
end

function v = get_field(s, f, default)
if isfield(s, f) && ~isempty(s.(f))
    v = s.(f);
else
    v = default;
end
end
