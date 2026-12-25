function ok = wfdbx_available()
% wfdbx_available - True if WFDB-x for MATLAB (package wfdbx) can be used by the tests.
%   If it is not on the path, the folder named by the environment variable
%   WFDBX_MATLAB (the matlab folder of a copy of
%   https://github.com/alphanumericslab/wfdb-x, the one that contains +wfdbx)
%   is added to the path. Tests that read WFDB records call
%   tc.assumeTrue(wfdbx_available(), ...) and are skipped without it.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

ok = ~isempty(which('wfdbx.read_record'));
d = getenv('WFDBX_MATLAB');
if ~ok && ~isempty(d) && isfolder(fullfile(d, '+wfdbx'))
    addpath(d);
    ok = ~isempty(which('wfdbx.read_record'));
end
end
