function tests = test_optional_deps
% The OSET entry points of the third-party tools kept in third_party/ with their own terms
% (ecg_delineate_wavedet, eeg_read_bdf, jade_r) raise OSET:missingDependency when their package is not on the
% path. Each test removes the package folder from the path and restores it.
tests = functiontests(localfunctions);
end

function hide(tc, fn)
% remove the folder of the package of fn (pkg.fun) from the path until the end of the test
p = which(fn);
if isempty(p), return; end
d = fileparts(p);
while contains(d, [filesep '+'])
    d = fileparts(d);
end
rmpath(d);
tc.addTeardown(@() addpath(d));
end

function test_ecg_delineate_wavedet_without_wavedet(tc)
hide(tc, 'oset_wavedet.ecg_delineate_wavedet');
tc.verifyError(@() ecg_delineate_wavedet(zeros(1, 1000), 500, 500), 'OSET:missingDependency');
tc.verifyError(@() require_wavedet('my_feature'), 'OSET:missingDependency');
% the message points to third_party/README.md for the terms and names no licence (maintainer, 2026-12-23)
try
    require_wavedet('my_feature');
    msg = '';
catch err
    msg = err.message;
end
tc.verifyNotEmpty(strfind(msg, 'third_party/README.md'));
tc.verifyEmpty(regexpi(msg, 'licen[cs]e|GPL|BSD', 'once'));
end

function test_eeg_read_bdf_without_reader(tc)
hide(tc, 'oset_eeg_read_bdf.eeg_read_bdf');
tc.verifyError(@() eeg_read_bdf('missing.bdf', 'all', 'n'), 'OSET:missingDependency');
tc.verifyError(@() require_eeg_read_bdf('my_feature'), 'OSET:missingDependency');
end

function test_jade_r_without_port(tc)
hide(tc, 'oset_jade.jade_r');
tc.verifyError(@() jade_r(randn(2, 100)), 'OSET:missingDependency');
end

function test_present_after_setup(tc)
% in a clone of the repository setup_oset puts the three packages on the path
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
% (each package whose folder is present; a clone without an optional folder, e.g. third_party/wavedet, skips it)
tc.assumeTrue(isfolder(fullfile(root, 'third_party', 'jade', 'oset-port', 'matlab')), 'not a clone of the repository');
tc.verifyNotEmpty(which('oset_jade.jade_r'));
if isfolder(fullfile(root, 'third_party', 'eeg-read-bdf', 'matlab'))
    tc.verifyNotEmpty(which('oset_eeg_read_bdf.eeg_read_bdf'));
end
if isfolder(fullfile(root, 'third_party', 'wavedet', 'matlab'))
    tc.verifyNotEmpty(which('oset_wavedet.ecg_delineate_wavedet'));
end
end
