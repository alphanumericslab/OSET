function y = saturation_tanh(x, param, varargin)
% saturation_tanh - Soft saturation of outlier samples by a tanh shape function.
%   Each channel is mapped through y = alpha*tanh(x/alpha), with a
%   saturation level alpha per channel. Samples small compared to alpha
%   pass almost unchanged (slope 1 at zero, about 1% reduction at
%   |x| = alpha/6), while large samples are compressed smoothly toward
%   +-alpha, which they never exceed. Unlike hard clipping, the mapping is
%   smooth and monotonic, so it limits spikes, motion artifacts or large
%   R-peaks before filtering or adaptive processing without creating
%   discontinuities. In 'ksigma' mode alpha is k times the standard
%   deviation of each channel; in 'absolute' mode it is given.
%
% Syntax:
%   y = saturation_tanh(x, param)
%   y = saturation_tanh(x, param, mode)
%
% Inputs:
%   x: Input data (any amplitude unit), a vector or a matrix (channels x
%       samples). A vector in any orientation is one channel, and the
%       output has the orientation of the input.
%   param: Saturation level parameter:
%       - mode 'ksigma' (default): the factor k (dimensionless, a number of
%         standard deviations); alpha = k times the standard deviation of each
%         channel.
%       - mode 'absolute': the saturation levels alpha (units of x), a scalar (the same
%         for all channels) or a vector with one value per channel; another
%         size is an error.
%   mode (optional): 'ksigma' or 'absolute'. Default ([]): 'ksigma'.
%       Another value is an error.
%
% Outputs:
%   y: Saturated data, same size and units as x, with |y| <= alpha per channel.
%       Channels with a zero saturation level (e.g. constant channels in
%       'ksigma' mode) return zeros, the limit of alpha*tanh(x/alpha) as
%       alpha -> 0+.
%
% Example:
%   % Limit an ECG (row vector) to about 3 standard deviations
%   y = saturation_tanh(ecg, 3);
%
% Revision History:
%   2020: First release
%   2023: Renamed from deprecated version TanhSaturation()
%   2026: Renamed from tanh_saturation (purpose-based names); tanh_saturation remains as a
%       deprecated wrapper
%   2026: Channels with a zero saturation level return zeros (the limit as
%       alpha -> 0+) instead of NaN; other channels unchanged
%   2026: Elementwise scaling (the diagonal-matrix products spread a NaN
%       sample to every channel, or a NaN channel to the whole output); a
%       param of another size in 'absolute' mode is an error (it stopped on
%       an undefined variable)
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels,
%       which gave zeros in 'ksigma' mode).
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

if nargin > 2 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 'ksigma';
end

switch mode
    case 'ksigma'
        alpha = param * std(x, [], 2); % k times the standard deviation of each channel
    case 'absolute'
        if isscalar(param)
            alpha = param * ones(size(x, 1), 1);
        elseif numel(param) == size(x, 1)
            alpha = param(:);
        else
            error('Parameter must be a scalar or a vector with the same number of elements as the data channels');
        end
    otherwise
        error('Undefined mode');
end

% Per-channel soft saturation alpha*tanh(x/alpha), row by row (elementwise, so a NaN sample
% stays in its own sample and channel)
alpha = alpha(:);
zero_alpha = alpha == 0; % e.g. constant channels in 'ksigma' mode
% alpha * tanh(x / alpha) -> 0 as alpha -> 0+: these channels return zeros (their scaling
% 1/alpha = Inf would give NaN at their zero samples), with the sign of x kept as in
% alpha .* tanh(x); NaN inputs stay NaN
alpha_safe = alpha;
alpha_safe(zero_alpha) = 1;
y = alpha_safe .* tanh(x ./ alpha_safe);
if any(zero_alpha)
    y(zero_alpha, :) = alpha(zero_alpha) .* tanh(x(zero_alpha, :));
end
if col_in, y = y.'; end
