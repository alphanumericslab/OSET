function [w, fused_var] = information_weights(S)
% information_weights - The weights and fused variance of all methods together,
%   stored for information by ecg_delineate_fusion_bayes_fit.
%
%   They are the non-negative BLUE weights of fusion_blue over the methods of
%   usable variance (finite and > 0). When no method has a usable variance (no
%   training records, or an unfloored SD of 0), the method of smallest variance
%   gets weight 1 (the first non-NaN one; the first when all are NaN), as the
%   calibration files have always stored it. Given the error covariance S
%   of the methods, the BLUE (best linear unbiased estimator, Aitken 1936)
%   weights minimise the variance w*S*w' of the fused estimate under
%   sum(w) = 1; fusion_blue also keeps them non-negative.
%
% Syntax:
%   [w, fused_var] = information_weights(S)
%
% Inputs:
%   S: Error covariance between the methods (ms^2), m x m
%
% Outputs:
%   w: 1 x m weights, 0 for a method without a usable variance
%   fused_var: Variance of the fused estimate (ms^2)
%
%   Errors: fusion_blue:methods (more than 12 methods of usable variance).
%
% References:
%   Aitken AC. On least squares and linear combination of observations. Proc R Soc
%   Edinb 1936;55:42-48. doi:10.1017/S0370164600014346
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

m = size(S, 1);
d = diag(S).';
usable = isfinite(d) & d > 0;    % the usable variances of fusion_blue
w = zeros(1, m);
if any(usable)
    % fusion_blue over the methods of usable variance alone, with zero values and biases: its weights and variance
    % are the BLUE weights of those methods (the others get 0)
    k = nnz(usable);
    cal = struct('method_names', {arrayfun(@(j) sprintf('m%d', j), 1 : k, 'UniformOutput', false)}, ...
        'bias', zeros(1, k), 'cov', S(usable, usable));
    [~, wu, info] = fusion_blue(zeros(1, k), cal);
    w(usable) = wu;
    fused_var = info.variance;
    return
end
% No usable variance: all the weight on the method of smallest variance
if any(isfinite(d))
    [~, k] = min(d);             % min skips NaN; the first on a tie
else
    k = 1;
end
w(k) = 1;
fused_var = S(k, k);
end
