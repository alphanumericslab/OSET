function [quantized, gain, bias] = approximate_quantizer(data, gain_mode, bias_mode)
% approximate_quantizer - Normalize data to the [-1, 1] range by a bias and a gain.
%
%   Removes a bias (zero, the mean or the median of all samples) and divides
%   the result by its maximum absolute value, so that the output spans
%   [-1, 1] with at least one sample at +1 or -1. This is the scaling step
%   that precedes uniform quantization: multiplying the output by
%   2^(b-1) - 1 and rounding gives b-bit signed integers without overflow,
%   and the data are recovered as bias + gain * quantized. The median bias is
%   robust to outliers and to skewed amplitude distributions (e.g. ECG with
%   tall R peaks).
%
% Syntax:
%   [quantized, gain, bias] = approximate_quantizer(data, gain_mode, bias_mode)
%
% Inputs:
%   data: Input data (any size); all samples share one bias and one gain. Any amplitude unit.
%   gain_mode: 'max' (maximum absolute value of data - bias) or
%       'max_plus_eps' (the same, with machine epsilon added to the divisor
%       to avoid a division by zero for constant data).
%   bias_mode: 'zero', 'mean' or 'median' (of all data samples).
%
% Outputs:
%   quantized: (data - bias) / gain (or / (gain + eps)), of the size of
%       data, in [-1, 1]. Dimensionless.
%   gain: Gain, max(abs(data(:) - bias)); for 'max_plus_eps' the returned
%       gain excludes the added eps. Units of data.
%   bias: Bias subtracted from the data. Units of data.
%
% Notes:
%   - The output is not rounded: it is the normalized (approximately
%     quantizable) data, not integers.
%   - With 'max', constant data give gain = 0 and NaN outputs; use
%     'max_plus_eps' when constant segments can occur.
%   - Undefined modes raise an error.
%
% Example:
%   % 12-bit signed integers of an ECG segment x, centered on its median
%   [u, gain, bias] = approximate_quantizer(x, 'max_plus_eps', 'median');
%   q = round(u * (2^11 - 1));                   % integers in [-2047, 2047]
%   x_hat = bias + gain * q / (2^11 - 1);        % reconstruction
%
% Revision History:
%   2023: First release
%   2026: Help header added
%   2026 (v5.1.0): The errors for an undefined bias or gain mode have identifiers
%       (approximate_quantizer:biasMode, approximate_quantizer:gainMode).
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Bias: a single offset for all samples (median: robust to outliers)
switch bias_mode
    case 'zero'
        bias = 0;
    case 'mean'
        bias = mean(data(:));
    case 'median'
        bias = median(data(:));
    otherwise
        error('approximate_quantizer:biasMode', 'Undefined bias calculation mode.');
end

data = data - bias;

% Gain: peak absolute value, so that the output reaches +1 or -1
switch gain_mode
    case 'max'
        gain = max(abs(data(:)));
        quantized = data / gain;
    case 'max_plus_eps'
        gain = max(abs(data(:)));
        quantized = data / (gain + eps); % eps guards constant data (gain = 0)
    otherwise
        error('approximate_quantizer:gainMode', 'Undefined gain calculation mode.');

end
