function out = run_case(c)
% run_case - Run one parity case in MATLAB and collect its outputs as a struct
%   with fields out_<name> (skip outputs are left out). Cases with a 'random'
%   seed call rng(seed) first; their random draws are logged (rng_rand,
%   rng_randn, rng_randi) when the recording shims in rng_recorder/ are on the
%   path, so that Python can replay them.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

args = cellfun(@oset_ref.decode_arg, c.args, 'UniformOutput', false);
n = numel(c.outputs);
res = cell(1, n);
recording = false;
if ~isempty(c.random)
    recorder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'rng_recorder');
    recording = nargout > 0;
    if recording
        w = warning('off', 'MATLAB:dispatcher:nameConflict');  % the shims shadow built-ins on purpose
        addpath(recorder);
        cleanup = onCleanup(@() restore(recorder, w));
        oset_ref.rng_log('reset');
    end
    rng(c.random);
end
[res{:}] = feval(c.matlab, args{:});
out = struct();
for i = 1 : n
    if ~strcmp(c.outputs(i).compare, 'skip')
        out.(['out_' c.outputs(i).name]) = res{i};
    end
end
if recording
    log = oset_ref.rng_log();
    out.rng_rand = log.rand;
    out.rng_randn = log.randn;
    out.rng_randi = log.randi;
end
end

function restore(recorder, w)
rmpath(recorder);
warning(w);
end
