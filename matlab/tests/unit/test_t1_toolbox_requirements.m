function tests = test_t1_toolbox_requirements
% Item 170: peak_det_two_stage_matched_filter needs no MATLAB toolbox: it calls
% peak_det_matched_filter_pwr_env with 8 arguments (default 'CAUSAL' mode), so filtfilt (mode
% 'NON-CAUSAL') is never reached; its own type argument is the trimmed_filter mode. Its help has
% no Requirements section. Mirrors python/tests/unit/test_t1_toolbox_requirements.py.
tests = functiontests(localfunctions);
end

function test_two_stage_matched_filter_help_has_no_requirements(tc)
txt = fileread(which('peak_det_two_stage_matched_filter'));
tc.verifyFalse(contains(txt, '% Requirements:'));
end

function test_two_stage_matched_filter_has_no_toolbox_row(tc)
csv_file = fullfile(fileparts(which('setup_oset')), '..', 'devtools', 'matlab_toolboxes.csv');
lines = splitlines(fileread(csv_file));
tc.verifyFalse(any(startsWith(lines, 'peak_det_two_stage_matched_filter,')));
end
