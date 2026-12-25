function example_reference(only)
% example_reference - Run the MATLAB examples listed in tests/reference/examples/parity.json
%   (from MATLAB's default random state) and save the listed variables to
%   tests/reference/examples/<domain>__example_<name>.mat for python/tests/test_examples.py.
%
%   example_reference            runs every example of tests/reference/examples/parity.json
%   example_reference(only)      runs the examples whose name contains one of
%                                the strings of the cell array only
%
%   Examples marked "random": true in tests/reference/examples/parity.json are run with the
%   recording shims of tests/reference/rng_recorder: their rand/randn/randi
%   draws are saved too (rng_rand, rng_randn, rng_randi), so that Python
%   replays MATLAB's random stream.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

root = fileparts(fileparts(fileparts(mfilename('fullpath')))); % the repository root (tests/reference is two levels down)
spec = jsondecode(fileread(fullfile(root, 'tests', 'reference', 'examples', 'parity.json')));
out_dir = fullfile(root, 'tests', 'reference', 'examples');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
addpath(fullfile(root, 'matlab')); setup_oset('nosave'); % toolbox + datasets, this session only
set(0, 'DefaultFigureVisible', 'off');
ex = spec.examples;
if ~iscell(ex), ex = num2cell(ex); end
if nargin < 1, only = {}; end
if ischar(only), only = {only}; end
recorder = fullfile(root, 'tests', 'reference', 'rng_recorder');
for k = 1 : numel(ex)
    e = ex{k};
    if ~isempty(only) && ~any(cellfun(@(s) contains(e.example, s), only)), continue; end
    vars = fieldnames(e.vars);
    if isfield(e, 'matlab')
        file = fullfile(root, e.matlab); % an example outside matlab/examples
    else
        file = fullfile(root, 'matlab', 'examples', [e.example '.m']);
    end
    random = isfield(e, 'random') && e.random;
    if random
        warning('off', 'MATLAB:dispatcher:nameConflict');
        addpath(recorder); addpath(fullfile(root, 'tests', 'reference'));
        oset_ref.rng_log('reset');
    end
    try
        s = run_example(file, vars);
    catch err
        if random, rmpath(recorder); end
        fprintf('FAIL %s: %s\n', e.example, err.message);
        close all force
        continue
    end
    if random
        rmpath(recorder);
        lg = oset_ref.rng_log();
        s.rng_rand = lg.rand; s.rng_randn = lg.randn; s.rng_randi = lg.randi;
    end
    save(fullfile(out_dir, [strrep(e.example, '/', '__') '.mat']), '-struct', 's', '-v7');
    fprintf('ok   %s\n', e.example);
    close all force
end
end

function s = run_example(file, vars)
% run in the base workspace (the examples start with clear)
evalin('base', sprintf('clear; rng(''default''); run(''%s'');', file));
s = struct();
for i = 1 : numel(vars)
    s.(vars{i}) = evalin('base', vars{i});
end
end
