function generate_reference(varargin)
% generate_reference - Run every parity case in MATLAB and save the golden
%   outputs to tests/reference/data/<function>/<case>.mat.
%
% Syntax: generate_reference()                   % all functions
%         generate_reference({'peak_det_simple'}) % selected functions
%
%   Run from a clean path (restoredefaultpath: the OSET functions under
%   test must not be shadowed by another OSET installation); the generator
%   adds the toolbox (matlab/setup_oset) itself. Commit the generated files.
%   Cases with a "random" seed are run after rng(seed) with the recording
%   shims of rng_recorder/, and their rand/randn/randi draws are saved with
%   the outputs (rng_rand, rng_randn, rng_randi) for replay in Python.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

here = fileparts(mfilename('fullpath')); % tests/reference: the cases, inputs and reference outputs
addpath(here);
p = oset_ref.paths();
addpath(p.matlab); setup_oset('nosave');
cases = oset_ref.load_cases(varargin{:});
nfail = 0;
for k = 1 : numel(cases)
    c = cases(k);
    folder = fullfile(p.data, c.func);
    if ~exist(folder, 'dir'), mkdir(folder); end
    target = fullfile(folder, [c.name '.mat']);
    try
        out = oset_ref.run_case(c);
        if c.expect_error
            fprintf(2, 'FAIL %s: expected an error\n', c.id); nfail = nfail + 1;
            continue
        end
        save(target, '-struct', 'out', '-v7');
        fprintf('ok   %s\n', c.id);
    catch err
        if c.expect_error
            out = struct('error_identifier', err.identifier); %#ok<NASGU>
            save(target, '-struct', 'out', '-v7');
            fprintf('ok   %s (expected error: %s)\n', c.id, err.message);
        else
            fprintf(2, 'FAIL %s: %s\n', c.id, err.message); nfail = nfail + 1;
        end
    end
end
fprintf('%d cases, %d failures\n', numel(cases), nfail);
if nfail > 0
    error('generate_reference:failures', '%d cases failed', nfail);
end
end
