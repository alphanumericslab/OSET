function [names, y] = calibrated_methods(values, cal)
% calibrated_methods - Bias-corrected estimates of the methods that give a fiducial point and are calibrated for it.
%
%   Returns the methods the Bayesian (BLUE) fusion can weight for one point
%   (fusion_blue's "present" set), with their estimates corrected by the
%   training bias. A method is kept when it gives the point (a finite value), and has a finite bias
%   and a usable variance (finite and > 0) in the calibration of the point; its
%   estimate is corrected by its training bias, y = x - b.
%
% Syntax:
%   [names, y] = calibrated_methods(values, cal)
%
% Inputs:
%   values: Struct {method: value (ms), [] or NaN when missing}; the field of a
%       method is matlab.lang.makeValidName of its name (third:C_std8 ->
%       third_C_std8)
%   cal: Calibration of the point (fields methods, bias_ms, cov_ms2)
%
% Outputs:
%   names: 1 x k cell array of the kept methods (their calibration names, in the
%       calibration's order)
%   y: 1 x k bias-corrected estimates (ms)
%
%   Errors: fusion_blue:calibration (a covariance that is not symmetric, or not
%   finite between two methods of usable variance).
%
% References:
%   See ecg_delineate_fusion_bayes.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); built on
%       the generic fusion_blue.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Map the methods to the columns of the point's calibration and let fusion_blue
% decide which are usable, so this selection always matches the fusion's.
pc = point_calibration(cal);
x = method_values(values, pc.method_names);
[~, ~, info] = fusion_blue(x, pc);
names = pc.method_names(info.present);
y = x(info.present) - pc.bias(info.present); % y = x - b
end
