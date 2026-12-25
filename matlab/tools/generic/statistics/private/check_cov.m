function check_cov(S, who)
% check_cov - The checks of a BLUE fusion covariance that fusion_blue relies on:
%   symmetric and finite between any two methods of usable variance.
%
%   Symmetric: NaN entries compared as equal, the others within a relative 1e-9
%   (the rounding of a sample covariance). Finite between any two methods of
%   usable variance (finite and > 0): the fit never writes a NaN there (in
%   covariance mode every entry comes from the complete records, in univariate
%   mode the off-diagonal is 0).
%
% Syntax:
%   check_cov(S, who)
%
% Inputs:
%   S: m x m covariance (units^2), NaN for null
%   who: Name of the calling function, the prefix of the error identifier
%
%   Errors: <who>:calibration (Python: FusionCalibrationError).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

symmetry_rtol = 1e-9;            % unitless: the rounding of a sample covariance
id = [who ':calibration'];
St = S.';
fin = isfinite(S) & isfinite(St);
if ~isequal(isfinite(S), isfinite(St)) || any(abs(S(fin) - St(fin)) > ...
        symmetry_rtol * max(abs(S(fin)), abs(St(fin))))
    error(id, 'calibration: cov must be symmetric');
end
usable = usable_variance(diag(S));
if any(~isfinite(S(usable, usable)), 'all')
    error(id, 'calibration: cov is not finite between two methods of usable variance');
end
end
