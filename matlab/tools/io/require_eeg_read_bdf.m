function require_eeg_read_bdf(feature)
% require_eeg_read_bdf - Stop with a clear error when the BDF reader of G. Tcheslavski is not on the path.
%   The BioSemi BDF reader eeg_read_bdf of Gleb Tcheslavski is kept in
%   third_party/eeg-read-bdf/ as an optional package with its author's terms
%   (see third_party/README.md), the MATLAB package oset_eeg_read_bdf. setup_oset adds
%   third_party/eeg-read-bdf/matlab to the path when the folder is present
%   (a clone of the repository). The OSET functions that read BDF files call
%   require_eeg_read_bdf first: if the package is on the path it returns
%   without output; otherwise it raises the error OSET:missingDependency,
%   whose message names the calling feature and how to get the package.
%
% Syntax:
%   require_eeg_read_bdf(feature)
%
% Inputs:
%   feature: Name of the function or feature that needs the reader, shown
%       in the error message (char or string).
%
% Outputs:
%   None. Errors with identifier OSET:missingDependency when the package
%   oset_eeg_read_bdf (oset_eeg_read_bdf.eeg_read_bdf) is not on the MATLAB
%   path.
%
% Notes:
%   Python counterpart: the private oset._optional.require_eeg_read_bdf,
%   which raises a ModuleNotFoundError with the command
%   pip install ./third_party/eeg-read-bdf/python (from the repository root).
%
% Example:
%   require_eeg_read_bdf('my_bdf_tool');   % errors if the reader is not available
%
% Revision History:
%   2026: First release
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(which('oset_eeg_read_bdf.eeg_read_bdf'))
    error('OSET:missingDependency', ['%s reads BioSemi BDF files with eeg_read_bdf (G. Tcheslavski, ' ...
        'MATLAB package oset_eeg_read_bdf), an optional package kept in third_party/eeg-read-bdf ' ...
        'of the OSET repository that is not on the path: run setup_oset from a clone of the repository, or ' ...
        'add third_party/eeg-read-bdf/matlab (the folder that contains +oset_eeg_read_bdf) to the path ' ...
        'with addpath; see matlab/README.md.'], char(feature));
end
end
