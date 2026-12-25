function x = method_values(values, names)
% method_values - The estimates of the methods of a point's calibration as a row
%   for fusion_blue, in the order of the methods.
%
% Syntax:
%   x = method_values(values, names)
%
% Inputs:
%   values: Struct {method (valid field name): value (ms), [] or NaN when missing}
%   names: Cell array of the method names of the calibration
%
% Outputs:
%   x: 1 x m values (ms), NaN where a method is missing, [] or not a number
%
% References:
%   See ecg_delineate_fusion_bayes.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, migration step 4a)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = NaN(1, numel(names));
for j = 1 : numel(names)
    f = matlab.lang.makeValidName(names{j});
    if isfield(values, f)
        v = values.(f);
        if (isnumeric(v) || islogical(v)) && isscalar(v)
            x(j) = double(v);
        end
    end
end
end
