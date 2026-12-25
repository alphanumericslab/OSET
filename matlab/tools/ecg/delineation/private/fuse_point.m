function [value, used, gated] = fuse_point(values, cal, gate_ms, gate_min_methods)
% fuse_point - Bayesian fusion of one fiducial point: fusion_blue with the method
%   names of the point's calibration mapped to its columns.
%
%   The methods that give the point are corrected by their training bias; with at
%   least gate_min_methods of them, a method whose corrected estimate lies more
%   than gate_ms from their median is left out (outlier gate); when the gate
%   leaves out every method the point is not delineated. The methods left are
%   weighted by their non-negative minimum-variance weights on the stored
%   covariance (fusion_blue).
%
% Syntax:
%   [value, used, gated] = fuse_point(values, cal, gate_ms, gate_min_methods)
%
% Inputs:
%   values: Struct {method (valid field name): value (ms), [] or NaN when missing}
%   cal: Calibration of the point (fields methods, bias_ms, cov_ms2)
%   gate_ms: Outlier gate (ms, finite and > 0); [] turns the gate off
%   gate_min_methods: Minimum number of methods for the gate to apply (count, an
%       integer >= 1)
%
% Outputs:
%   value: Fused value (ms), or [] when no method gives the point or the gate leaves
%       out every method
%   used: Struct {method (valid field name): weight used} of the methods the gate
%       leaves (weight 0 included); struct() when value is []
%   gated: true when the outlier gate left out every method ("all methods gated
%       out")
%
%   Errors: those of fusion_blue (fusion_blue:gate, fusion_blue:gate_min_methods,
%   fusion_blue:calibration).
%
% References:
%   See ecg_delineate_fusion_bayes.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Built on the generic fusion_blue (migration step 4a)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The point's calibration in fusion_blue's form, and the methods' estimates in its column order.
pc = point_calibration(cal);
names = pc.method_names;
x = method_values(values, names);
% Bias correction, outlier gate and non-negative BLUE weights.
[est, w, info] = fusion_blue(x, pc, gate=gate_ms, gate_min_methods=gate_min_methods);
gated = ~isempty(info.events);
value = []; used = struct();
% No method left (none gives the point, or the gate left out all): the point is not delineated.
if ~any(info.used)
    return
end
value = est;
% Weights of the methods kept, by their struct field names.
for j = find(info.used)
    used.(matlab.lang.makeValidName(names{j})) = w(j);
end
end
