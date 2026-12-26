function tests = test_example_reference
% test_example_reference - The generator of the paired-example references
%   (tests/reference/example_reference.m) fails loudly: an example that errors
%   makes it throw example_reference:failures and deletes the stale reference,
%   while the other examples of the list are still written (v5.1.0, audit 14-13).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
tc.TestData.ref = fullfile(root, 'tests', 'reference');
tc.TestData.old_path = path;
addpath(tc.TestData.ref);
end

function teardownOnce(tc)
path(tc.TestData.old_path);
end

function [folder, spec] = scratch(tc)
folder = tempname; mkdir(folder);
tc.addTeardown(@() rmdir(folder, 's'));
fid = fopen(fullfile(folder, 'example_good.m'), 'w'); fprintf(fid, 'answer = 42;\n'); fclose(fid);
fid = fopen(fullfile(folder, 'example_bad.m'), 'w'); fprintf(fid, 'answer = 1; error(''scratch:bad'', ''this example fails'');\n'); fclose(fid);
s.examples = {struct('example', 'scratch/example_bad', 'matlab', fullfile(folder, 'example_bad.m'), 'vars', struct('answer', 'answer')), ...
              struct('example', 'scratch/example_good', 'matlab', fullfile(folder, 'example_good.m'), 'vars', struct('answer', 'answer'))};
spec = fullfile(folder, 'parity.json');
fid = fopen(spec, 'w'); fprintf(fid, '%s', jsonencode(s)); fclose(fid);
end

function test_failing_example_throws_and_deletes_its_stale_reference(tc)
[folder, spec] = scratch(tc);
out = fullfile(folder, 'out'); mkdir(out);
stale = fullfile(out, 'scratch__example_bad.mat');
answer = 0; save(stale, 'answer'); % the reference written by an earlier version of the example
w = warning;
tc.verifyError(@() quiet(@() example_reference({}, spec, out)), 'example_reference:failures');
tc.verifyFalse(exist(stale, 'file') == 2, 'the stale reference of the failed example must be deleted');
good = load(fullfile(out, 'scratch__example_good.mat')); % the examples after the failure are still run
tc.verifyEqual(good.answer, 42);
tc.verifyEqual(warning, w, 'the warning state must be restored');
tc.verifyFalse(any(strcmp(strsplit(path, pathsep), fullfile(tc.TestData.ref, 'rng_recorder'))), ...
    'the recording shims must not stay on the path');
end

function test_examples_that_run_do_not_throw(tc)
[folder, spec] = scratch(tc);
out = fullfile(folder, 'out');
quiet(@() example_reference({'example_good'}, spec, out)); % only: the failing example is not selected
good = load(fullfile(out, 'scratch__example_good.mat'));
tc.verifyEqual(good.answer, 42);
tc.verifyFalse(exist(fullfile(out, 'scratch__example_bad.mat'), 'file') == 2);
end

function quiet(f) %#ok<INUSD>
% run f without its printed lines
evalc('f()');
end
