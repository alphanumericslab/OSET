% run_matlab_tests - Run the OSET MATLAB test suite (parity + unit tests) on a
%   clean path. Exits with an error if any test fails (for CI).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

here = fileparts(mfilename('fullpath'));
restoredefaultpath;
addpath(fullfile(here, '..')); setup_oset('nosave'); % session only (the saved path is not changed)
set(groot, 'DefaultFigureVisible', 'off'); % the tests and examples draw figures: keep them off screen
addpath(fullfile(here, '..', '..', 'tests', 'reference'), here, fullfile(here, 'unit'));
results = runtests({fullfile(here, 'test_parity.m'), fullfile(here, 'unit')});
disp(table(results));
fprintf('%d passed, %d failed, %d incomplete\n', sum([results.Passed]), ...
    sum([results.Failed]), sum([results.Incomplete]));
assertSuccess(results);
