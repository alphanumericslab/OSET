function require_wavedet(feature, hint)
% require_wavedet - Stop with a clear error when the wavedet port is not on the path.
%   The wavedet ECG delineator (the port of ecg-kit) is kept in
%   third_party/wavedet/ as an optional package with its own terms (see
%   third_party/README.md), the MATLAB package oset_wavedet. setup_oset adds third_party/wavedet/matlab
%   to the path when the folder is present (a clone of the repository). The
%   OSET functions that need wavedet call require_wavedet first: if
%   oset_wavedet is on the path it returns without output; otherwise it
%   raises the error OSET:missingDependency, whose message names the
%   calling feature and how to get the package, instead of MATLAB's
%   "Unable to resolve the name oset_wavedet..." error.
%
% Syntax:
%   require_wavedet(feature)
%   require_wavedet(feature, hint)
%
% Inputs:
%   feature: Name of the function or feature that needs wavedet, shown in
%       the error message (char or string).
%   hint: Optional text appended to the error message (char or string; e.g.
%       an option that runs the feature without wavedet). Default ''.
%
% Outputs:
%   None. Errors with identifier OSET:missingDependency when the package
%   oset_wavedet (oset_wavedet.ecg_delineate_wavedet) is not on the MATLAB
%   path.
%
% Notes:
%   Python counterpart: the private oset._optional.require_wavedet, which
%   raises a ModuleNotFoundError with the command
%   pip install ./third_party/wavedet/python (from the repository root).
%
% Example:
%   require_wavedet('my_delineator');   % errors if wavedet is not available
%   out = oset_wavedet.ecg_delineate_wavedet(ecg, 500, rpeaks);
%
% Revision History:
%   2026: First release
%   2026: optional hint appended to the message (the 12-lead fusion names its
%       wavedet='exclude' option there)
%   2026: the message tells the user how to include wavedet in the installation
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(hint)
    hint = '';
else
    hint = [' ' char(hint)];
end
if isempty(which('oset_wavedet.ecg_delineate_wavedet'))
    error('OSET:missingDependency', ['%s needs wavedet (the ecg-kit port, MATLAB package oset_wavedet), ' ...
        'which is not on the MATLAB path. wavedet is an optional package with its own terms (see ' ...
        'third_party/README.md), in the folder third_party/wavedet of the OSET repository. To include it in your installation: get ' ...
        'the full repository (git clone https://github.com/alphanumericslab/OSET), then run setup_oset from ' ...
        'its matlab folder (it adds third_party/wavedet/matlab to the path), or add that folder (the one ' ...
        'that contains +oset_wavedet) with addpath; see matlab/README.md.%s'], ...
        char(feature), hint);
end
end
