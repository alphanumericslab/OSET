function cal = ecg_delineate_fusion_bayes_fit(errors, methods, opts)
% ecg_delineate_fusion_bayes_fit - Calibration of one fiducial point of the
%   Bayesian fusion of delineators (ecg_delineate_fusion_bayes) from the
%   training errors of its methods.
%
%   Each delineator (method) has, on a training set with reference
%   annotations, an error per record for the fiducial point (method minus
%   reference, ms). The fusion combines the methods by the best linear
%   unbiased estimator (Aitken 1936), which needs each method's bias and the
%   covariance of their errors. The fit is the generic fusion_blue_fit with the
%   ECG floor of the SDs:
%     - robust bias (median) and robust SD (1.4826 x the median absolute
%       deviation, consistent with the SD for Gaussian errors) of each method
%       over its own records;
%     - every SD at least sd_floor_ms (default 2 / sqrt(6) ms, the sampling
%       floor of a point against a reference quantized at 500 Hz);
%     - the error covariance over the records where all methods give the point
%       and whose errors lie within trim_sd robust SDs of their medians (outlier
%       trimming), its diagonal floored at the squared floor, when there are at
%       least per_entry such records per entry of the covariance; otherwise the
%       robust variances alone (a diagonal covariance, mode 'univariate').
%   This function puts the result in the layout of the calibration files of
%   ecg_delineate_fusion_bayes (by method name, ms, rounded to 3 decimals as
%   Python rounds them), with, for information, the correlations, the
%   non-negative minimum-variance weights of all methods together and their
%   fused SD. The details of the fit are in the help of fusion_blue_fit; the
%   use of the calibration in the help of ecg_delineate_fusion_bayes.
%
% Syntax:
%   cal = ecg_delineate_fusion_bayes_fit(errors, methods)
%   cal = ecg_delineate_fusion_bayes_fit(errors, methods, Name=Value)
%
% Inputs:
%   errors: Struct {method: vector over the training records of the method's
%       error against the reference (ms), NaN where the method gives no point};
%       all of the same length, aligned by record (any orientation); the field
%       of a method is matlab.lang.makeValidName of its name
%   methods: Cell array (or string array) of the method names fused, in order
%       (the rows and columns of the covariance)
%   Name-Value options:
%   per_entry: Minimum number of trimmed records per entry of the covariance
%       matrix (count, an integer >= 1; default 10); below it, S is diagonal
%   trim_sd: Records whose errors lie farther than this many robust SDs from
%       their medians are left out of the covariance (unitless, finite and > 0;
%       default 3)
%   sd_floor_ms: Floor of every robust SD (ms; default 2 / sqrt(6)): the
%       sampling floor of a point against a reference quantized at 500 Hz,
%       Ts / sqrt(6) with Ts = 2 ms (a robust SD of 0, when most errors are
%       equal, would make the covariance singular)
%
% Outputs:
%   cal: Struct with the fields
%       methods: cell array of the method names
%       mode: 'covariance' or 'univariate'
%       n_records: struct {method: count of records with the point}
%       n_all_methods, n_covariance, n_needed_for_covariance: counts of the
%           records where all methods give the point, of the trimmed records
%           used for the covariance, and of those needed for it
%       bias_ms, sd_ms: structs {method: ms}, rounded to 3 decimals
%       cov_ms2: m x m covariance (ms^2), rounded to 3 decimals
%       corr: m x m correlation matrix, rounded to 3 decimals
%       weights: struct {method: weight} of all methods together, every method
%           a field (0 for a method without a usable variance); rounded to 4
%           decimals
%       fused_sd_ms: SD of the fused estimate (ms, 3 decimals)
%   Aggregate values only. Struct fields of the methods are
%   matlab.lang.makeValidName of their names.
%
% Notes:
%   Errors: ecg_delineate_fusion_bayes_fit:errors (methods with different
%   numbers of records); those of fusion_blue_fit
%   (fusion_blue_fit:min_records_per_entry, fusion_blue_fit:trim_sd,
%   fusion_blue_fit:sd_floor, ...).
%   When no method has a usable variance (no training records), the method of
%   smallest variance (the first, when none is finite) gets weight 1.
%
% Example:
%   % QRS-onset errors (ms) of three delineators on the training records:
%   errors = struct('ours', e1, 'wavedet', e2, 'lsim', e3);
%   cal = ecg_delineate_fusion_bayes_fit(errors, {'ours', 'wavedet', 'lsim'});
%   cal.weights        % the share of each delineator in the fused onset
%
% References:
%   Aitken AC. On least squares and linear combination of observations. Proc R
%   Soc Edinb 1936;55:42-48. doi:10.1017/S0370164600014346
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Built on the generic fusion_blue_fit (outputs unchanged); every method
%       is a field of the stored weights (0 without a usable variance)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    errors struct
    methods
    opts.per_entry = 10
    opts.trim_sd = 3.0
    opts.sd_floor_ms = 2.0 / sqrt(6)
end
% Decimals of the stored values, as in the calibration files.
decimals = 3;                    % of the stored bias, SD, covariance and correlation (ms, ms^2, unitless)
weight_decimals = 4;             % of the stored weights
methods = cellstr(methods);
methods = methods(:).';
fields = cellfun(@matlab.lang.makeValidName, methods, 'UniformOutput', false);
m = numel(methods);
% One column of errors per method, in the order of methods.
cols = cell(1, m);
for j = 1 : m
    cols{j} = double(errors.(fields{j})(:));
end
sizes = cellfun(@numel, cols);
if any(sizes ~= sizes(1))
    error('ecg_delineate_fusion_bayes_fit:errors', 'errors: the methods have different numbers of records %s', ...
        ['[' strjoin(arrayfun(@num2str, sizes, 'UniformOutput', false), ', ') ']']);
end
% Robust bias, SD and (trimmed) covariance of the errors, with the ECG floor of the SDs.
E = [cols{:}];                   % records x methods
g = fusion_blue_fit(E, methods, trim_sd=opts.trim_sd, sd_floor=opts.sd_floor_ms, ...
    min_records_per_entry=opts.per_entry, units='ms');
bias = g.bias; sd = g.sd; S = g.cov;
% Weights and fused SD of all methods together, stored for information (the run time recomputes them from the
% rounded covariance). Every method has a weight: 0 for a method without a usable variance (no records).
[w, fused_var] = information_weights(S);
corr = S ./ sqrt(diag(S) * diag(S).');   % the error correlations, for information
cal = struct();
cal.methods = methods;
cal.mode = g.mode;
cal.n_records = struct();
cal.bias_ms = struct();
cal.sd_ms = struct();
for j = 1 : m
    cal.n_records.(fields{j}) = g.n_records(j);
end
cal.n_all_methods = sum(all(isfinite(E), 2));   % records where every method gives the point
cal.n_covariance = g.n_covariance;
cal.n_needed_for_covariance = g.n_needed;
% The stored values round as Python's round does: correctly rounded on the binary value (2.675 is stored as
% 2.67499... and gives 2.67), not half away from zero on the decimal digits, so that both languages write the same
% calibration files.
for j = 1 : m
    cal.bias_ms.(fields{j}) = py_round(bias(j), decimals);
    cal.sd_ms.(fields{j}) = py_round(sd(j), decimals);
end
cal.cov_ms2 = py_round(S, decimals);
cal.corr = py_round(corr, decimals);
cal.weights = struct();
for j = 1 : m
    cal.weights.(fields{j}) = py_round(w(j), weight_decimals);
end
cal.fused_sd_ms = py_round(sqrt(fused_var), decimals);
end

function y = py_round(x, n)
% Python's round(x, n), elementwise: the decimal with n digits nearest to the exact binary value of x (ties to even).
% sprintf prints the exact binary value correctly rounded, which is what Python's round computes; NaN and Inf are
% kept.
y = x;
for i = 1 : numel(x)
    if isfinite(x(i))
        y(i) = str2double(sprintf('%.*f', n, x(i)));
    end
end
end
