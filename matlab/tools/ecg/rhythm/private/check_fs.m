function fs = check_fs(fs, fname)
% check_fs - fs as a double; an error naming fs when it is missing ([]) or not positive.
%
%   Shared by the rhythm functions from ecg-diagnosis (rr_interval_series,
%   ecg_rate, p_qrs_pairing, rhythm_regularity); _rhythm_common.check_fs of
%   the Python version.
%
% Syntax:
%   fs = check_fs(fs, fname)
%
% Inputs:
%   fs: Sampling frequency (Hz); [] stands for Python None.
%   fname: Name of the calling function (the error identifier is fname:fs).
%
% Outputs:
%   fs: The sampling frequency as a double scalar.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(fs)
    error([fname ':fs'], 'fs (the sampling frequency in Hz) is required');
end
fs = double(fs);
% "~(fs > 0)" also rejects a NaN fs.
if ~isscalar(fs) || ~(fs > 0)
    error([fname ':fs'], 'fs must be positive, got %s', py_float_str(fs(1)));
end
end

function s = py_float_str(v)
% py_float_str - Python repr of a float: nan, inf, -inf, 3.0, or the shortest digits that read back as v.
if isnan(v)
    s = 'nan';
elseif isinf(v)
    s = repmat('-', 1, v < 0);
    s = [s 'inf'];
elseif v == fix(v) && abs(v) < 1e16
    s = sprintf('%.1f', v);
else
    for p = 1 : 17
        s = sprintf('%.*g', p, v);
        if str2double(s) == v
            break
        end
    end
end
end
