function x_filtered = freq_domain_equalizer(x, method, params, varargin)
% freq_domain_equalizer - Frequency-domain equalization: smooths the Fourier magnitude while preserving the phase.
%   The DFT of each channel is computed and its magnitude is smoothed
%   across frequency, either globally or only at outlier bins, while the
%   phase is kept; the inverse DFT gives the equalized signal. Narrow
%   spectral peaks (e.g. power-line harmonics or other narrowband
%   interference in an ECG, EEG or EMG recording) are thereby flattened to
%   the level of their spectral neighborhood, without designing a notch
%   for each peak (see Method).
%
% Syntax:
%   x_filtered = freq_domain_equalizer(x, method, params)
%   x_filtered = freq_domain_equalizer(x, method, params, plot_flag)
%
% Inputs:
%   x: Input signal, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   method: Equalization method: 'GLOBAL_EQ', 'MED_PERCENTILE', 'MED_MSE'
%       or 'MEAN_MSE' (see Method); another value is an error.
%   params: Structure of the parameters of the selected method:
%       - 'GLOBAL_EQ':
%         - 'diff_order_or_filter_coefs': Difference order (scalar) or
%           filter coefficients (vector) of the Tikhonov smoothness prior.
%           Default 2, with a warning.
%         - 'lambda': Regularization parameter of the Tikhonov smoothing
%           (required). See smoothness_prior_filter_tikhonov.
%       - 'MED_PERCENTILE', 'MED_MSE' and 'MEAN_MSE':
%         - 'half_wlen': Half-width of the sliding median (mean in
%           'MEAN_MSE') window, in frequency bins (integer). Larger values
%           smooth more but may reduce the spectral resolution.
%         - 'filtering_perctile': Percentile (0 to 100) of the magnitudes of
%           each channel above which bins can be replaced. Suggested range:
%           5 to 10.
%       - 'MED_PERCENTILE' also:
%         - 'outlier_percentile': Percentile p (0 to 100) of the outlier
%           band: a magnitude outside the [min(p, 100 - p),
%           max(p, 100 - p)] percentiles of its sliding window is an
%           outlier. Suggested range: 5 to 20 (signal dependent).
%       - 'MED_MSE' and 'MEAN_MSE' also:
%         - 'outlier_rel_deviation': Relative deviation threshold k (a
%           factor): a bin is an outlier when the difference between the
%           original and the smoothed magnitude exceeds k times the smoothed
%           magnitude (10: a deviation above 10 times the smoothed
%           magnitude). Suggested range: 5 to 20 (signal dependent).
%       The former field name 'outlier_mse_percentage' (both meanings) is
%       still accepted, with a deprecation warning. A missing required
%       field is an error.
%   plot_flag (optional): 1 to plot each channel and its spectrum before
%       and after equalization. Default: 0 (no plot).
%
% Outputs:
%   x_filtered: Equalized signal (real), same size as x. Units of x.
%
% Method:
%   - 'GLOBAL_EQ': the magnitude is smoothed at every frequency by
%     smoothness_prior_filter_tikhonov (a smoothness-prior penalty on its
%     differences across frequency).
%   - 'MED_PERCENTILE': a bin is an outlier when its magnitude lies outside
%     the [min(p, 100 - p), max(p, 100 - p)] percentiles of its sliding
%     window of 2*half_wlen + 1 bins; outliers are replaced by the median
%     of the window.
%   - 'MED_MSE' / 'MEAN_MSE': the magnitude is smoothed by a sliding median
%     / mean of 2*half_wlen + 1 bins; a bin is an outlier when it differs
%     from the smoothed magnitude by more than k times the smoothed
%     magnitude, and outliers are replaced by the smoothed value.
%   In the last three methods only bins above the filtering_perctile
%   percentile of the magnitude of their channel can be replaced (low-level
%   bins are kept). In all methods the magnitude is then made even (|X(k)|
%   averaged with its mirror |X(T-k)|, T the number of samples, DC
%   excluded) so that the output is real. The windows are cut
%   at the ends of the spectrum (the spectrum is centered by fftshift, so DC
%   is in the middle and the windows run across it).
%
% Example:
%   x = randn(8, 1000); % Example input multichannel noise signal
%   params.half_wlen = 5;
%   params.filtering_perctile = 5;
%   params.outlier_rel_deviation = 10;
%   plot_flag = 1;
%   x_filtered = freq_domain_equalizer(x, 'MED_MSE', params, plot_flag);
%
% Revision History:
%   2023: First release
%   2026: An unknown method is an error (it stopped later on an undefined
%       variable). outlier_mse_percentage renamed after its meaning:
%       outlier_percentile ('MED_PERCENTILE') and outlier_rel_deviation
%       ('MED_MSE', 'MEAN_MSE'); the old name is accepted with a
%       deprecation warning. Results unchanged.
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels and
%       returned unchanged).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

if nargin > 3 && ~isempty(varargin{1})
    plot_flag = varargin{1};
else
    plot_flag = 0;
end

N = size(x, 1);
T = size(x, 2);
% Magnitude spectrum, centered (DC in the middle) so that the sliding windows
% run continuously across DC
X = fft(x, T, 2);

X_shifted = fftshift(X, 2);
X_shifted_abs = abs(X_shifted);

switch method
    case 'GLOBAL_EQ'
        if isfield(params, 'diff_order_or_filter_coefs')
            diff_order_or_filter_coefs = params.diff_order_or_filter_coefs;
        else
            diff_order_or_filter_coefs = 2;
            warning('Undefined Tikhonov regularization model order set to 2');
        end
        if isfield(params, 'lambda')
            lambda = params.lambda;
        else
            error('params.lambda undefined');
        end
        % Smoothness-prior smoothing of the magnitude across frequency (all bins)
        X_shifted_abs_refined = smoothness_prior_filter_tikhonov(X_shifted_abs, diff_order_or_filter_coefs, lambda);
    case 'MED_PERCENTILE'
        if isfield(params, 'filtering_perctile')
            filtering_perctile = params.filtering_perctile;
        else
            error('params.filtering_perctile undefined');
        end
        if isfield(params, 'half_wlen')
            half_wlen = params.half_wlen;
        else
            error('params.half_wlen undefined');
        end
        outlier_percentile = outlier_param(params, 'outlier_percentile');
        X_shifted_abs_filtered = zeros(size(X_shifted));
        I_filtered_indexes = false(size(X_shifted));
        filtering_threshold = prctile(X_shifted_abs, filtering_perctile, 2); % only magnitudes above this percentile can be replaced
        low = min([outlier_percentile, 100 - outlier_percentile]);
        high = max([outlier_percentile, 100 - outlier_percentile]);
        % Sliding window (cut at the ends): a bin outside the [low, high]
        % percentiles of its window is an outlier; the window median is its
        % replacement
        for t = 1 : T
            indexes = max(t - half_wlen, 1) : min(t + half_wlen, T);
            pctl = prctile(X_shifted_abs(:, indexes), [low, high], 2);
            I_filtered_indexes(:, t) = (X_shifted_abs(:, t) < pctl(:, 1) | X_shifted_abs(:, t) > pctl(:, 2)) ...
                & X_shifted_abs(:, t) > filtering_threshold;
            X_shifted_abs_filtered(:, t) = median(X_shifted_abs(:, indexes), 2);
        end

        % Only the outlier bins are replaced by the smoothed magnitude
        X_shifted_abs_refined = X_shifted_abs;
        X_shifted_abs_refined(I_filtered_indexes) = X_shifted_abs_filtered(I_filtered_indexes); % only the outlier bins are replaced
    case 'MED_MSE'
        if isfield(params, 'filtering_perctile')
            filtering_perctile = params.filtering_perctile;
        else
            error('params.filtering_perctile undefined');
        end
        if isfield(params, 'half_wlen')
            half_wlen = params.half_wlen;
        else
            error('params.half_wlen undefined');
        end
        outlier_rel_deviation = outlier_param(params, 'outlier_rel_deviation');
        X_shifted_abs_filtered = zeros(size(X_shifted));
        % Sliding median of the magnitude (window cut at the ends)
        for t = 1 : T
            indexes = max(t - half_wlen, 1) : min(t + half_wlen, T);
            X_shifted_abs_filtered(:, t) = median(X_shifted_abs(:, indexes), 2);
        end

        % Outliers: deviation from the smoothed magnitude above k times the
        % smoothed magnitude, among the bins above the filtering percentile
        original_smoothed_diff = X_shifted_abs - X_shifted_abs_filtered;
        filtering_threshold = prctile(X_shifted_abs, filtering_perctile, 2); % only magnitudes above this percentile can be replaced
        I_filtered_indexes = abs(original_smoothed_diff) > outlier_rel_deviation * X_shifted_abs_filtered & X_shifted_abs > repmat(filtering_threshold, 1, T);

        X_shifted_abs_refined = X_shifted_abs;
        X_shifted_abs_refined(I_filtered_indexes) = X_shifted_abs_filtered(I_filtered_indexes); % only the outlier bins are replaced
    case 'MEAN_MSE'
        if isfield(params, 'filtering_perctile')
            filtering_perctile = params.filtering_perctile;
        else
            error('params.filtering_perctile undefined');
        end
        if isfield(params, 'half_wlen')
            half_wlen = params.half_wlen;
        else
            error('params.half_wlen undefined');
        end
        outlier_rel_deviation = outlier_param(params, 'outlier_rel_deviation');
        X_shifted_abs_filtered = zeros(size(X_shifted));
        % Sliding mean of the magnitude (window cut at the ends)
        for t = 1 : T
            indexes = max(t - half_wlen, 1) : min(t + half_wlen, T);
            X_shifted_abs_filtered(:, t) = mean(X_shifted_abs(:, indexes), 2);
        end

        % Outliers: deviation from the smoothed magnitude above k times the
        % smoothed magnitude, among the bins above the filtering percentile
        original_smoothed_diff = X_shifted_abs - X_shifted_abs_filtered;
        filtering_threshold = prctile(X_shifted_abs, filtering_perctile, 2); % only magnitudes above this percentile can be replaced
        I_filtered_indexes = abs(original_smoothed_diff) > outlier_rel_deviation * X_shifted_abs_filtered & X_shifted_abs > repmat(filtering_threshold, 1, T);

        X_shifted_abs_refined = X_shifted_abs;
        X_shifted_abs_refined(I_filtered_indexes) = X_shifted_abs_filtered(I_filtered_indexes); % only the outlier bins are replaced
    otherwise
        error('Undefined method');
end

% Back to the DFT order; the magnitude is made even (bin k averaged with bin
% T - k, DC excluded), so that with the odd phase of a real signal the
% output is real
X_abs_refined = ifftshift(X_shifted_abs_refined, 2);
X_abs_refined(:, 2:end) = (X_abs_refined(:, 2:end) + X_abs_refined(:, end:-1:2)) / 2;

% Equalized magnitude with the original phase, back to the time domain
X_shifted_phase = angle(X); % phase of the (unshifted) DFT
X_filtered =  X_abs_refined .* exp(1j*X_shifted_phase);
x_filtered = real(ifft(X_filtered, T, 2)); % real() removes the rounding residue

% Signals and spectra before and after equalization
if plot_flag
    for ch = 1 : N
        figure
        plot(x(ch, :));
        hold on
        plot(x_filtered(ch, :));
        title(['Ch #', num2str(ch)]);
        legend('Original', 'Filtered');
        xlabel('Samples');
        ylabel('Amplitude');
        grid
    end

    for ch = 1 : N
        f = (0:T-1)/T;
        figure
        plot(f, 20*log10(abs(X(ch, :))));
        hold on
        plot(f, 20*log10(abs(X_filtered(ch, :))));
        legend('Original', 'Filtered');
        title(['Ch #', num2str(ch), ' spectrum']);
        xlabel('Normalized frequency');
        ylabel('Magnitude (dB)');
        grid
    end
end
if col_in, x_filtered = x_filtered.'; end

function v = outlier_param(params, name)
% outlier_param - Outlier threshold of the method from params: the field
% name ('outlier_percentile' or 'outlier_rel_deviation'), else the
% deprecated 'outlier_mse_percentage' (with a deprecation warning), else an
% error.
if isfield(params, name)
    v = params.(name);
elseif isfield(params, 'outlier_mse_percentage')
    warning('freq_domain_equalizer:deprecatedField', ...
        'params.outlier_mse_percentage is deprecated: use params.%s.', name);
    v = params.outlier_mse_percentage;
else
    error('params.%s undefined', name);
end
