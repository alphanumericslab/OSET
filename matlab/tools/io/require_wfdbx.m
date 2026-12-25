function require_wfdbx(feature)
% require_wfdbx - Stop with a clear error when WFDB-x for MATLAB is not on the path.
%   WFDB (PhysioNet) records are read with WFDB-x (MATLAB package wfdbx),
%   an optional package that is installed separately from OSET. The OSET
%   functions that read WFDB records call require_wfdbx before their first
%   wfdbx call: if WFDB-x is on the path it returns without output;
%   otherwise it raises the error OSET:missingDependency, whose message
%   names the calling feature and how to install WFDB-x, instead of
%   MATLAB's "Unable to resolve the name wfdbx..." error.
%
% Syntax:
%   require_wfdbx(feature)
%
% Inputs:
%   feature: Name of the function or feature that needs WFDB-x, shown in
%       the error message (char or string).
%
% Outputs:
%   None. Errors with identifier OSET:missingDependency when the package
%   wfdbx (wfdbx.read_record) is not on the MATLAB path.
%
% Notes:
%   To install WFDB-x, get a copy of https://github.com/alphanumericslab/wfdb-x
%   and add its matlab folder (the one that contains +wfdbx) to the path
%   with addpath; see matlab/README.md (Reading WFDB records: WFDB-x).
%   Python counterpart: the private oset._optional.require_wfdbx, which
%   raises a ModuleNotFoundError with the command pip install wfdb-x.
%
% Example:
%   require_wfdbx('my_wfdb_reader');   % errors if WFDB-x is not installed
%   rec = wfdbx.read_record('100', 'physical', true);
%
% Revision History:
%   2026: First release
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(which('wfdbx.read_record'))
    error('OSET:missingDependency', ['%s reads WFDB records with WFDB-x for MATLAB (package wfdbx), ' ...
        'an optional package that is not on the path: get https://github.com/alphanumericslab/wfdb-x ' ...
        'and add its matlab folder (the one that contains +wfdbx) to the path with addpath; ' ...
        'see matlab/README.md (Reading WFDB records: WFDB-x).'], char(feature));
end
end
