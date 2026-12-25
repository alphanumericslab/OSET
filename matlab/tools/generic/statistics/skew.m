function [skw, m, sd] = skew(data, flag)
% skew - Skewness, mean and standard deviation of each row (channel) of a data matrix.
%
%   The skewness of channel c is the third central moment over the cube of the
%   standard deviation, both with the 1/T (biased) normalisation:
%       g1 = m3 / m2^(3/2),  m_k = (1/T) sum_t (x(t) - mean(x))^k,
%   computed over the non-NaN samples of the channel. It is 0 for a symmetric
%   distribution, positive for a long right tail and negative for a long left
%   tail, and it does not depend on the mean or the scale of the data. On ECG,
%   for instance, the skewness of a lead (or of a separated component) is large
%   when the QRS complexes stand out of the baseline, and its sign gives the
%   polarity of the dominant peaks. With flag = 0 the bias-corrected estimate
%   G1 = g1 sqrt(T (T - 1)) / (T - 2) is returned (T >= 3 samples). The result
%   equals skewness(data, flag, 2) of the Statistics and Machine Learning
%   Toolbox, without the need for that toolbox.
%
% Syntax:
%   [skw, m, sd] = skew(data)
%   [skw, m, sd] = skew(data, flag)
%
% Inputs:
%   data: N channels x T samples data matrix (a row vector is one channel; any
%       amplitude unit).
%   flag (optional): 1 (default) biased estimate g1, 0 bias-corrected
%       estimate G1, as in MATLAB's skewness(data, flag, 2).
%
% Outputs:
%   skw: Skewness vector (N x 1), unitless; NaN samples are ignored. NaN with
%       flag = 0 for fewer than 3 non-NaN samples. A constant channel gives 0/0
%       (NaN), or a meaningless value when round-off leaves a tiny residual
%       around its mean (e.g. a channel of 0.1 values).
%   m: Mean vector (N x 1), units of data (NaN samples not ignored).
%   sd: Standard deviation vector (N x 1), units of data, with the 1/(T - 1)
%       normalisation of std (NaN samples not ignored).
%
% Notes:
%   The statistics are always taken along the second dimension: a column
%   vector is T channels of one sample each (skw NaN); pass a single channel as
%   a row vector.
%
% Example:
%   % Skewness of the leads of a multichannel ECG (channels x samples):
%   [skw, m, sd] = skew(ecg);
%
% References:
%   Joanes DN, Gill CA. Comparing measures of sample skewness and kurtosis.
%   J R Stat Soc Ser D (The Statistician) 1998;47(1):183-189, doi:10.1111/1467-9884.00122.
%
% Revision History:
%   2019: First release
%   2023: Added documentation
%   2026: Skewness computed as MATLAB's skewness (third central moment over the
%       biased variance to the power 1.5, NaNs ignored, optional bias
%       correction flag). The former formula (m3 - 3*m*sd^2 - m^3)/sd^3 used the
%       unbiased sd in an identity that needs the biased one, so the result
%       depended on the mean of the data.
%
% Authors:
%   Reza Sameni, 2019-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Mean and (1/(T - 1)) standard deviation of each channel, returned as such.
m = mean(data, 2);
sd = std(data, [], 2);

if nargin < 2 || isempty(flag)
    flag = 1;
end
if ~(isequal(flag, 0) || isequal(flag, 1))
    error('skew: flag must be 0 or 1.');
end
% Third central moment over the biased variance^1.5, NaN samples ignored: the computation of
% MATLAB's skewness(data, flag, 2), invariant to the mean and the scale of the data.
x0 = data - mean(data, 2, 'omitnan');
s2 = mean(x0.^2, 2, 'omitnan'); % biased variance
m3 = mean(x0.^3, 2, 'omitnan');
skw = m3 ./ s2.^1.5;
if flag == 0
    % Bias correction sqrt(n (n - 1)) / (n - 2), with n the non-NaN samples per channel.
    n = sum(~isnan(data), 2);
    n(n < 3) = NaN; % bias correction is not defined for n < 3
    skw = skw .* sqrt((n - 1)./n) .* n./(n - 2);
end
