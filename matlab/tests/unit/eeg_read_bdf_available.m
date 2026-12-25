function ok = eeg_read_bdf_available()
% eeg_read_bdf_available - True if the BDF reader (MATLAB package oset_eeg_read_bdf) can be used by the tests.
%   The BioSemi BDF reader of G. Tcheslavski is kept in
%   third_party/eeg-read-bdf/ with its author's terms (see third_party/README.md); setup_oset adds
%   third_party/eeg-read-bdf/matlab to the path when the folder is present.
%   Tests that read BDF files (directly, or through emg_trials_from_bdf)
%   call tc.assumeTrue(eeg_read_bdf_available(), ...) and are skipped
%   without it, as the Python tests skip without the extra oset[bdf].
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

ok = ~isempty(which('oset_eeg_read_bdf.eeg_read_bdf'));
end
