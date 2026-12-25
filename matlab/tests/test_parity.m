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
                tc.verifyError(@() oset_ref.run_case(c), ref.error_identifier);
                return
            end
            out = oset_ref.run_case(c);
            for i = 1 : numel(c.outputs)
                o = c.outputs(i);
                if strcmp(o.compare, 'skip'), continue; end
                f = ['out_' o.name];
                [ok, msg] = oset_ref.compare(out.(f), ref.(f), o);
                tc.verifyTrue(ok, msg);
            end
        end
    end
end
