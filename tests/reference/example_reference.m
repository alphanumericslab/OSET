function example_reference(only, spec_file, out_dir)
% example_reference - Run the MATLAB examples listed in tests/reference/examples/parity.json
%   (from MATLAB's default random state) and save the listed variables to
%   tests/reference/examples/<domain>__example_<name>.mat for python/tests/test_examples.py.
%
%   example_reference            runs every example of tests/reference/examples/parity.json
%   example_reference(only)      runs the examples whose name contains one of
%                                the strings of the cell array only
%   example_reference(only, spec_file, out_dir)   reads the list from another file and
%                                writes the references to another folder (used by the
%                                test of this function; a "matlab" path of the list may
%                                then be absolute)
%
%   Examples marked "random": true in tests/reference/examples/parity.json are run with the
%   recording shims of tests/reference/rng_recorder: their rand/randn/randi
%   draws are saved too (rng_rand, rng_randn, rng_randi), so that Python
%   replays MATLAB's random stream. The examples listed without variables
%   ("vars": {} with a "reason") have no reference and are not run.
%
%   An example that fails is reported, its previous reference file is deleted (a
%   stale reference would let the Python example test pass against the results of
%   the old MATLAB code), the other examples are still run, and the function ends
%   with the error example_reference:failures. The path and the warning state are
%   restored when the function returns.
%
%   Revision History:
%   2026: First release
%   2026 (v5.1.0): A failing example ends the run with an error
%       (example_reference:failures) and its stale reference file is deleted, instead
%       of a printed line and a normal return; the recorder path and the warning
%       state are restored on return; optional spec_file and out_dir.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

root = fileparts(fileparts(fileparts(mfilename('fullpath')))); % the repository root (tests/reference is two levels down)
if nargin < 1, only = {}; end
if ischar(only), only = {only}; end
if nargin < 2 || isempty(spec_file), spec_file = fullfile(root, 'tests', 'reference', 'examples', 'parity.json'); end
if nargin < 3 || isempty(out_dir), out_dir = fullfile(root, 'tests', 'reference', 'examples'); end
spec = jsondecode(fileread(spec_file));
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
addpath(fullfile(root, 'matlab')); setup_oset('nosave'); % toolbox + datasets, this session only
visible = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
recorder = fullfile(root, 'tests', 'reference', 'rng_recorder');
w = warning; % the state of every warning, restored on return (also after an error)
cleanup = onCleanup(@() restore(recorder, w, visible)); %#ok<NASGU>
addpath(fullfile(root, 'tests', 'reference'));
ex = spec.examples;
if ~iscell(ex), ex = num2cell(ex); end
failed = {};
for k = 1 : numel(ex)
    e = ex{k};
    if ~isempty(only) && ~any(cellfun(@(s) contains(e.example, s), only)), continue; end
    vars = {};
    if isfield(e, 'vars') && isstruct(e.vars), vars = fieldnames(e.vars); end
    if isempty(vars), continue; end % listed with a reason, nothing to compare
    if isfield(e, 'matlab') && ~isempty(e.matlab)
        file = e.matlab; % an example outside matlab/examples (relative to the repository root, or absolute)
        if ~(strncmp(file, filesep, 1) || ~isempty(regexp(file, '^[A-Za-z]:', 'once'))), file = fullfile(root, file); end
    else
        file = fullfile(root, 'matlab', 'examples', [e.example '.m']);
    end
    target = fullfile(out_dir, [strrep(e.example, '/', '__') '.mat']);
    random = isfield(e, 'random') && ~isempty(e.random) && e.random;
    if random
        warning('off', 'MATLAB:dispatcher:nameConflict'); % the shims shadow built-ins on purpose
        addpath(recorder);
        oset_ref.rng_log('reset');
    end
    try
        s = run_example(file, vars);
    catch err
        if random, rmpath(recorder); end
        fprintf(2, 'FAIL %s: %s\n', e.example, err.message);
        failed{end + 1} = e.example; %#ok<AGROW>
        if exist(target, 'file'), delete(target); end % never keep the reference of the code that ran before
        close all force
        continue
    end
    if random
        rmpath(recorder);
        lg = oset_ref.rng_log();
        s.rng_rand = lg.rand; s.rng_randn = lg.randn; s.rng_randi = lg.randi;
    end
    save(target, '-struct', 's', '-v7');
    fprintf('ok   %s\n', e.example);
    close all force
end
if ~isempty(failed)
    error('example_reference:failures', '%d examples failed (their reference files were deleted): %s', ...
        numel(failed), strjoin(failed, ', '));
end
end

function restore(recorder, w, visible)
if any(strcmp(strsplit(path, pathsep), recorder)), rmpath(recorder); end
warning(w);
set(0, 'DefaultFigureVisible', visible);
end

function s = run_example(file, vars)
% run in the base workspace (the examples start with clear)
evalin('base', sprintf('clear; rng(''default''); run(''%s'');', file));
s = struct();
for i = 1 : numel(vars)
    s.(vars{i}) = evalin('base', vars{i});
end
end
