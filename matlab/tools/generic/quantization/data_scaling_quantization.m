function [data_quant, bias, gains, max_amp, snr, snr_med, num_quant_levs] = data_scaling_quantization(data, method, params)
% data_scaling_quantization - Scale, saturate and quantize multichannel data to signed integers.
%
%   Converts floating-point multichannel data (e.g. ECG leads) to b-bit
%   signed integers, as needed before writing WFDB or other integer-format
%   files, and reports the resulting quantization SNR of each channel. Each
%   channel is processed independently:
%     1) its mean is optionally removed (returned in bias);
%     2) its amplitude is optionally limited, either softly by a hyperbolic
%        tangent at k_sigma_sat standard deviations ('tanh_sat'), which
%        compresses rare large excursions (artifacts, pacing spikes) while
%        leaving the bulk of the samples almost linear, or by hard clipping
%        at +/- clip_level ('clip');
%     3) it is scaled by the gain max_amp / max|saturated channel|, so that
%        the full integer range [-max_amp, max_amp] is used, and rounded.
%   Limiting the amplitude before scaling gives the typical samples more
%   quantization levels (a higher SNR for the bulk of the signal) at the
%   cost of distorting the excursions beyond the saturation level.
%
% Syntax:
%   [data_quant, bias, gains, max_amp, snr, snr_med, num_quant_levs] = data_scaling_quantization(data, method, params)
%
% Inputs:
%   data: Multichannel data (channels x samples). A vector in any
%       orientation (row or column) is one channel. Any amplitude unit.
%   method: Scaling/saturation method:
%       'max_scale': no saturation; each channel is scaled to the full range.
%       'tanh_sat': each channel x is replaced by gamma * tanh(x / gamma),
%           with gamma = params.k_sigma_sat times its standard deviation
%           (channels whose maximum absolute value is below gamma are not
%           saturated).
%       'clip': the channels are clipped at +/- params.clip_level (in the
%           units of data, after the optional mean removal).
%   params: Structure with the fields:
%       quant_bits: Number of quantization bits (integer, 2 to 54: above 54
%           bits the codes are not exact in double precision; 1 bit leaves
%           only the code 0).
%       k_sigma_sat: Saturation level in standard deviations ('tanh_sat'
%           only; dimensionless).
%       clip_level: Clipping level ('clip' only), in the units of data.
%       plot_mode: 'samples' (data, saturated/clipped and reconstructed
%           data), 'errors' (saturation and quantization errors) or 'noplots'.
%       remove_mean: Remove the mean of each channel before quantization
%           (true or false); the means are returned in bias.
%
% Outputs:
%   data_quant: Quantized data (channels x samples; a vector input gives one
%       row, 1 x samples), of the smallest of the types int8, int16, int32 and
%       int64 that holds quant_bits bits, every code within
%       [-max_amp, max_amp]. Integer (ADC-like) units.
%   bias: Channel means removed before quantization (1 x channels; zeros if
%       remove_mean is false). Units of data.
%   gains: Channel gains (1 x channels), in integer units per data unit:
%       data_quant = round(gains .* saturated data).
%   max_amp: Maximum quantized amplitude, 2^(quant_bits-1) - 1 (WFDB
%       reserves -2^(quant_bits-1) for missing samples). Integer units.
%   snr: Quantization SNR of each channel (dB): power of the (mean-removed)
%       data over the mean power of data - reconstructed data, which
%       includes the saturation error.
%   snr_med: The same against the median error power (less sensitive to
%       the few saturated samples).
%   num_quant_levs: Number of distinct values of each channel of the input
%       (e.g. to reveal the resolution of already digitized data).
%
% Notes:
%   - The data are approximated from the quantized samples as
%     bias(ch) + double(data_quant(ch, :)) / gains(ch), i.e. for all the
%     channels bias(:) + double(data_quant) ./ gains(:) (bias and gains are
%     rows: broadcast them against the channels explicitly).
%   - The codes are kept within [-max_amp, max_amp], so a finite sample never
%     maps to the reserved missing-sample code -2^(quant_bits-1).
%     The saturation is not inverted: the samples beyond the saturation
%     level stay compressed in the reconstruction.
%   - An all-zero (or, with remove_mean, constant) channel is quantized to
%     zeros, with an infinite gain (NaN with 'tanh_sat') and NaN SNRs.
%   - Undefined methods or plot modes and a quant_bits that is not an
%     integer from 2 to 54 raise an error (data_scaling_quantization:quant_bits
%     for the bits).
%
% Example:
%   params = struct('quant_bits', 8, 'k_sigma_sat', 3, 'plot_mode', 'noplots', 'remove_mean', true);
%   [q, bias, gains] = data_scaling_quantization(randn(4, 1000), 'tanh_sat', params);
%   x_hat = bias(:) + double(q) ./ gains(:);   % reconstruction (channels x samples)
%
% Revision History:
%   2023: First release (DataScalingQuantization)
%   2026: Renamed (snake_case); DataScalingQuantization remains as a
%       deprecated wrapper. The saturated/clipped data are quantized (the
%       unsaturated data were quantized, so 'tanh_sat' and 'clip' only
%       saturated at the integer range); 'clip' clips both polarities (only
%       the positive values were clipped).
%   2026-12-24: quant_bits is an integer from 2 to 54: above 54 bits the
%       limits are not exact in double precision and a finite sample could
%       reach the reserved missing code, 1 bit leaves only the code 0; the
%       codes are kept within [-max_amp, max_amp], so a finite sample never
%       maps to -2^(quant_bits-1); a vector in any orientation (row or
%       column) is one channel, returned as a 1 x samples row (pre-release
%       review, item 16)
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

min_bits = 2;                    % 1 bit leaves only the code 0 in the symmetric range [-max_amp, max_amp]
max_bits = 54;                   % every integer up to 2^53 is exact in double (53-bit significand)
if isvector(data)
    data = data(:).';            % a vector, in any orientation, is one channel (1 x samples)
end
num_ch = size(data, 1);
% Smallest signed integer type that holds quant_bits bits
bits = params.quant_bits;
if islogical(bits) || ~isnumeric(bits) || ~isscalar(bits) || ~isfinite(bits) || mod(bits, 1) ~= 0 ...
        || bits < min_bits || bits > max_bits
    error('data_scaling_quantization:quant_bits', ['Unsupported number of quantization bits: %s (an integer ' ...
        'from %d to %d: above %d bits the codes are not exact in double precision; 1 bit leaves only the ' ...
        'code 0)'], num2str(bits), min_bits, max_bits, max_bits);
elseif bits <= 8
    quant_dtype = 'int8';
elseif bits <= 16
    quant_dtype = 'int16';
elseif bits <= 32
    quant_dtype = 'int32';
else
    quant_dtype = 'int64';
end

% Number of distinct values of each input channel (its existing quantization levels)
num_quant_levs = zeros(1, num_ch);
for ch = 1 : num_ch
    num_quant_levs(ch) = length(find(diff(sort(data(ch, :))))) + 1;
end

% Remove the channel means
bias = zeros(1, num_ch);
if params.remove_mean
    for ch = 1 : num_ch
        bias(ch) = mean(data(ch, :));
        data(ch, :) = data(ch, :) - bias(ch);
    end
end

% Limit the amplitudes, so that the gains below spend the integer range on the bulk of the
% samples rather than on rare large excursions
data_sat = data;
switch method
    case 'max_scale'
    case 'tanh_sat'
        for ch = 1 : num_ch
            gamma = params.k_sigma_sat * std(data(ch, :));
            % Soft limiter: linear for |x| << gamma, tends to +/- gamma beyond
            if gamma <= max(abs(data(ch, :))) % channels already below gamma are left as they are
                data_sat(ch, :) = gamma * tanh(data(ch, :) / gamma);
            end
        end
    case 'clip'
        data_sat = min(max(data, -params.clip_level), params.clip_level);
    otherwise
        error('Undefined data scaling/saturation method.');
end

% Quantize: scale each limited channel to the full range [-max_amp, max_amp] and round
gains = zeros(1, num_ch);
% -2^(quant_bits-1) is left free (WFDB missing-sample code); integer arithmetic, exact in double up to max_bits
max_amp = double(bitshift(int64(1), bits - 1) - 1);
data_quant = zeros(size(data), quant_dtype);
for ch = 1 : num_ch
    gains(ch) = max_amp / max(abs(data_sat(ch, :)));
    % the codes stay within [-max_amp, max_amp]: a rounding of gains * max|x| above max_amp never reaches the
    % reserved code
    r = round(gains(ch) * data_sat(ch, :));
    r(r > max_amp) = max_amp;    % comparisons leave a NaN as it is (min/max would not)
    r(r < -max_amp) = -max_amp;
    data_quant(ch, :) = cast(r, quant_dtype);
end

% Quantization SNR against the original (mean-removed) data: the error includes the
% saturation/clipping distortion as well as the rounding noise
snr = zeros(1, num_ch);
snr_med = zeros(1, num_ch);
data_approx = zeros(size(data));
for ch = 1 : num_ch
    data_approx(ch, :) = double(data_quant(ch, :)) / gains(ch);
    er = data(ch, :) - data_approx(ch, :);
    snr(ch) = 10*log10(mean(data(ch, :).^2) / mean(er.^2));
    snr_med(ch) = 10*log10(mean(data(ch, :).^2) / median(er.^2));
end

switch params.plot_mode
    case {'samples', 'errors'}
        for ch = 1 : num_ch
            figure
            hold on
            if strcmp(params.plot_mode, 'samples')
                plot(data(ch, :)); plot(data_sat(ch, :)); plot(data_approx(ch, :));
                legend('data', 'saturated/clipped', 'reconstructed');
            else
                plot(data(ch, :) - data_sat(ch, :)); plot(data(ch, :) - data_approx(ch, :));
                legend('data - saturated/clipped', 'data - quantized');
            end
            title(['Ch#: ', num2str(ch)]);
            ylabel('Amplitude');
            xlabel('Samples');
            grid
        end
    case 'noplots'
    otherwise
        error('Undefined plot mode');
end
end
