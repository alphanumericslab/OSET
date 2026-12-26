classdef test_parity < matlab.unittest.TestCase
    % test_parity - MATLAB regression against the committed golden data
    %   (tests/reference/data). The same cases are run by the Python parity
    %   tests (python/tests/test_parity.py).
    %
    %   Reza Sameni, 2026
    %   The Open-Source Electrophysiological Toolbox
    %   https://github.com/alphanumericslab/OSET

    properties (TestParameter)
        c = test_parity.all_cases()
    end

    methods (Static)
        function [ok, msg] = expected_error(c, ref)
            % An expect_error case passes when the function raises the error whose identifier was stored
            % with the reference (never empty: an error without identifier, as a bug raises before the
            % intended validation, does not satisfy the case) and whose message matches the case's
            % error_match (a regular expression; required, the same text as for the Python error).
            ok = false;
            if ~isfield(ref, 'error_identifier') || isempty(ref.error_identifier)
                msg = sprintf('%s: the stored error has no identifier (give the MATLAB error an identifier and regenerate the reference)', c.id);
                return
            end
            if isempty(c.error_match)
                msg = sprintf('%s: an expect_error case needs "error_match" (a regular expression for the message)', c.id);
                return
            end
            try
                oset_ref.run_case(c);
            catch err
                if ~strcmp(err.identifier, ref.error_identifier)
                    msg = sprintf('%s: error %s (%s), expected %s', c.id, err.identifier, err.message, ref.error_identifier);
                elseif isempty(regexp(err.message, c.error_match, 'once'))
                    msg = sprintf('%s: the error message "%s" does not match "%s"', c.id, err.message, c.error_match);
                else
                    ok = true; msg = '';
                end
                return
            end
            msg = sprintf('%s: expected an error', c.id);
        end

        function s = all_cases()
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', 'reference'));
            cases = oset_ref.load_cases();
            s = struct();
            for k = 1 : numel(cases)
                s.(matlab.lang.makeValidName(strrep(cases(k).id, '/', '__'))) = cases(k);
            end
        end
    end

    methods (Test, TestTags = {'parity'})
        function golden(tc, c)
            % the cases of the BDF reader kept in third_party/ (an optional package) are skipped when
            % it is not on the path, as the Python parity tests skip without the extra
            if any(strcmp(c.func, {'eeg_read_bdf', 'emg_trials_from_bdf'}))
                tc.assumeNotEmpty(which('oset_eeg_read_bdf.eeg_read_bdf'), ...
                    'the BDF reader (third_party/eeg-read-bdf) is not on the path');
            end
            p = oset_ref.paths();
            ref = load(fullfile(p.data, c.func, [c.name '.mat']));
            if c.expect_error
                [ok, msg] = test_parity.expected_error(c, ref);
                tc.verifyTrue(ok, msg);
                return
            end
            out = oset_ref.run_case(c);
            for i = 1 : numel(c.outputs)
                o = c.outputs(i);
                if strcmp(o.compare, 'skip'), continue; end
                f = ['out_' o.name];
                tc.assertTrue(isfield(ref, f), sprintf('%s: no reference output %s (regenerate: generate_reference)', c.id, f));
                [ok, msg] = oset_ref.compare(out.(f), ref.(f), o);
                tc.verifyTrue(ok, msg);
            end
        end
    end
end
