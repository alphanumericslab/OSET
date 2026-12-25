function out = rng_log(kind, values)
% rng_log - Random-draw log for the parity cases with a 'random' seed.
%   oset_ref.rng_log('reset')         clears the log
%   oset_ref.rng_log(kind, values)    appends values(:) (kind: rand, randn, randi)
%   log = oset_ref.rng_log()          returns the log struct
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

persistent log
if isempty(log) || (nargin == 1 && strcmp(kind, 'reset'))
    log = struct('rand', zeros(0, 1), 'randn', zeros(0, 1), 'randi', zeros(0, 1));
end
if nargin == 2
    log.(kind) = [log.(kind); double(values(:))];
end
out = log;
end
