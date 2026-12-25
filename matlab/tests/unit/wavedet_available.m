function ok = wavedet_available()
% wavedet_available - True if the wavedet port (MATLAB package oset_wavedet) can be used by the tests.
%   The wavedet port of ecg-kit is kept in third_party/wavedet/ with its
%   own terms (see third_party/README.md); setup_oset adds third_party/wavedet/matlab to the
%   path when the folder is present. Tests that run wavedet (directly, or
%   through the 12-lead delineation and features, whose default fusion uses
%   it) call tc.assumeTrue(wavedet_available(), ...) and are skipped without
%   it.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

ok = ~isempty(which('oset_wavedet.ecg_delineate_wavedet'));
end
