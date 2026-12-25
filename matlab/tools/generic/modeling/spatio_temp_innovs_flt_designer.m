function [h, A, S_mean, S_median, S_max, S_min, S_max_min_avg] = spatio_temp_innovs_flt_designer(template_records, varargin)
% spatio_temp_innovs_flt_designer - Designs an innovations filter from ensembles of multichannel random processes.
%
%   A wide-sense stationary random process can be modeled as white noise
%   filtered by an innovations filter, whose squared magnitude response is
%   the power spectral density (PSD) of the process. This function designs
%   one innovations filter per channel from an ensemble of multichannel
%   recordings, so that new realizations with the same spectra can be
%   synthesized by filtering white noise (e.g., realistic EEG or noise
%   backgrounds for ECG/EEG simulations). The steps are:
%   1. Optional spatial decorrelation of every record (none, PCA or ICA
%      with JADE), so that the channels can be modeled independently; the
%      mixing matrix A maps the filtered sources back to the channels.
%   2. Optional normalization of every channel (zero mean unless keep_mean,
%      unit variance).
%   3. Two-sided Welch PSD of every channel of every record (Hamming
%      windows, default segmentation of pwelch), and its mean, median,
%      maximum, minimum and max-min average over the ensemble; when the mean
%      is not kept, the DC bin of every spectrum is set to the global minimum.
%   4. Optional smoothing of the selected spectrum with a second-order
%      smoothness-prior (Tikhonov) filter, clipped at zero and symmetrized.
%   5. Linear-phase filter: the zero-phase impulse response is the inverse
%      DFT of the square root of the spectrum, of which the central
%      filter_len taps are kept; minimum-phase filter: the spectral factor
%      of the autocorrelation of that response (firminphase).
%
% Syntax:
%   [h, A, S_mean, S_median, S_max, S_min, S_max_min_avg] = spatio_temp_innovs_flt_designer(template_records)
%   [h, A, S_mean, S_median, S_max, S_min, S_max_min_avg] = spatio_temp_innovs_flt_designer(template_records, params)
%
% Inputs:
%   template_records: channels x samples matrix, or a cell array of such
%       matrices (the ensemble of realizations of the multichannel process;
%       all with the same number of channels). A vector is a single channel.
%       Any amplitude unit.
%   params: (optional) structure with the following fields; missing fields
%       take the defaults (a list of the parameters used is displayed when
%       any field other than filter_len and plot_results is missing):
%       spatial_filter_type: 'BY_PASS' (default), 'PCA' or 'ICA' - spatial
%           filter applied before the innovations filter design
%       normalize_records: true (default)/false - normalize the channels
%       fs: sampling frequency in Hz, used in the plots only; required with
%           plot_results (no default: error
%           spatio_temp_innovs_flt_designer:fs). The design works on the
%           DFT bins and needs no fs
%       keep_mean: true (default)/false - keep or remove the channel-wise
%           means
%       spectral_len: number of spectral estimation bins (default 512)
%       filter_len: innovations filter length (default 512). Best practice
%           is filter_len = spectral_len (but this may result in long
%           impulse responses). The filter is the central part of the
%           zero-phase impulse response (the spectral_len-point inverse DFT
%           of the square root of the spectrum), lags -K to K with
%           K = floor((filter_len - 1)/2): truncated when
%           filter_len < spectral_len, zero beyond the spectral_len-point
%           response when longer (for an even spectral_len the lag
%           spectral_len/2 is split in halves between +/-). For an even
%           filter_len the first tap (lag -filter_len/2, with no symmetric
%           counterpart) is zero, so the response is symmetric about tap
%           filter_len/2 + 1.
%       smooth_spectrum: true (default)/false - smooth the estimated
%           spectrum before the filter design
%       lambda: Tikhonov regularization parameter of the spectral smoothing
%           (dimensionless; default 10000)
%       spectral_averaging_method: 'MEAN', 'MEDIAN' (default), 'MAX', 'MIN'
%           or 'MAX_MIN_AVG' - spectrum of the ensemble used for the design
%       innovation_filter_type: 'LINEAR_PHASE' (default) or 'MIN_PHASE'.
%           In 'MIN_PHASE' mode filter_len must be odd (an even value is
%           incremented with a warning). 'MIN_PHASE' is slow for long
%           filters and needs firminphase (DSP System Toolbox); it is not
%           recommended unless a minimum-phase filter is specifically
%           required.
%       plot_results: true/false (default) - plot the spectra and filters
%
% Outputs:
%   h: 1 x channels cell array of the innovations filters (row vectors of
%       filter_len taps), in the units of the spatially filtered records
%       (dimensionless when normalize_records is true), for unit-variance
%       white innovations
%   A: channels x channels mixing matrix of the spatial filter (identity,
%       PCA eigenvectors or pinv of the JADE separating matrix, of the last
%       record)
%   S_mean, S_median, S_max, S_min, S_max_min_avg: channels x spectral_len
%       two-sided spectra (mean, median, maximum, minimum and average of
%       the maximum and minimum over the ensemble)
%       Power spectral densities per rad/sample, in the squared units of
%       the spatially filtered records (dimensionless when normalize_records
%       is true).
%
% Requirements:
%   Signal Processing Toolbox (pwelch, freqz)
%   DSP System Toolbox, optional (firminphase): only for 'MIN_PHASE' filters
%
% Notes:
%   - Synthesis: white noise filtered by h{ch} has the selected spectrum of
%     source ch (of the normalized records when normalize_records is true);
%     A mixes the synthetic sources back into channels.
%   - An error is raised for records with different numbers of channels or
%     an unknown innovations filter type.
%
% Example:
%   See examples/generic/example_spatio_temp_innovs_flt_designer.m (EEG
%   ensemble, median spectra, linear-phase filters).
%
% References:
%   A. Papoulis and S. U. Pillai (2002). Probability, Random Variables and
%       Stochastic Processes, 4th ed., McGraw-Hill (innovations filter and
%       spectral factorization).
%
% Revision History:
%   2023: First release
%   2026: ICA mode uses jade_r (JADE by J.-F. Cardoso, included in OSET)
%   2026: The impulse response is the spectral_len-point inverse DFT,
%       centred, of which the central filter_len taps are kept (the
%       filter_len-point inverse DFT truncated or zero-padded the spectrum,
%       not the impulse response); for an even filter_len the unpaired tap is
%       zero (the flip-average paired lag l with -l - 1, multiplying the
%       response by cos(w/2)) (matlab_issues items 103, 104); plot_results
%       defaults to false (was true), as in equalizer_filter_design
%       (matlab_issues item 111)
%   2026: Python fixed to read a column vector as a single channel, as here;
%       results unchanged here.
%   2026: params.fs has no default (was 1): it is required with
%       plot_results, the only use of fs (the design is unchanged).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Load the default parameters
default_params = DefaultParameters();
if nargin > 1
    params = varargin{1};
else
    params = default_params;
end

incomplete_parameter_list = false;
% Check and assign parameter values
if ~isfield(params, 'spatial_filter_type')
    params.spatial_filter_type = default_params.spatial_filter_type;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'normalize_records')
    params.normalize_records = default_params.normalize_records;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'keep_mean')
    params.keep_mean = default_params.keep_mean;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'spectral_len')
    params.spectral_len = default_params.spectral_len;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'filter_len')
    params.filter_len = default_params.filter_len;
end
if ~isfield(params, 'smooth_spectrum')
    params.smooth_spectrum = default_params.smooth_spectrum;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'lambda') && params.smooth_spectrum == true
    params.lambda = default_params.lambda;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'spectral_averaging_method')
    params.spectral_averaging_method = default_params.spectral_averaging_method;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'innovation_filter_type')
    params.innovation_filter_type = default_params.innovation_filter_type;
    incomplete_parameter_list = true;
end
if ~isfield(params, 'plot_results')
    params.plot_results = default_params.plot_results;
end
% fs (Hz) is used in the plots only, and has no default
if params.plot_results && (~isfield(params, 'fs') || ~(isnumeric(params.fs) && isscalar(params.fs) && isfinite(params.fs) && params.fs > 0))
    error('spatio_temp_innovs_flt_designer:fs', 'params.fs (the sampling frequency, in Hz) is required with plot_results');
end
if incomplete_parameter_list
    disp('Parameter list is incomplete. Using default parameters:');
    disp(params);
end

% Convert into cell format if input is a single matrix
if isvector(template_records)
    template_records = template_records(:)'; % Channels are row-wise
end
if ~iscell(template_records)
    template_records = {template_records};
end

N_channels = size(template_records{1}, 1); % Number of channels
for k = 2:length(template_records)
    if N_channels ~= size(template_records{k}, 1)
        error('All records should have the same number of channels.');
    end
end

% Mean removal factor of the normalization (0: keep the mean)
if params.keep_mean
    mean_factor = 0;
else
    mean_factor = 1;
end

% Check and correct filter length for minimum-phase mode
if mod(params.filter_len, 2) == 0 && isequal(params.innovation_filter_type, 'MIN_PHASE')
    params.filter_len = params.filter_len + 1;
    warning(['Filter length needs to be odd in minimum-phase mode. New filter size: ', num2str(params.filter_len)]);
end

P = zeros(length(template_records), N_channels, params.spectral_len);
for k = 1:length(template_records)
    x = template_records{k};
    % Perform PCA, ICA, or bypass spatial filter
    switch params.spatial_filter_type
        case 'BY_PASS'
            x_decomposed = x;
            A = eye(N_channels);
        case 'PCA'
            [U, ~] = eig(cov(x'));
            x_decomposed = U' * x;
            A = U;
        case 'ICA'
            B = jade_r(x);
            x_decomposed = B * x;
            A = pinv(B);
    end

    % Optional normalization of every channel of the record
    if params.normalize_records
        x_normalized = (x_decomposed - mean_factor * repmat(mean(x_decomposed, 2), 1, size(x_decomposed, 2))) ./ repmat(std(x_decomposed, [], 2), 1, size(x_decomposed, 2));
    else
        x_normalized = x_decomposed;
    end

    % Two-sided Welch PSD of every channel (Hamming windows, pwelch defaults)
    P(k, :, :) = pwelch(x_normalized', [], [], params.spectral_len, 'twosided')';
end

% Ensemble statistics of the spectra (channels x spectral_len)
S_mean = shiftdim(mean(P, 1), 1);
S_median = shiftdim(median(P, 1), 1);
S_max = shiftdim(max(P, [], 1), 1);
S_min = shiftdim(min(P, [], 1), 1);
S_max_min_avg = (S_max + S_min) / 2;

% Without the mean, the DC bin is set to the global minimum so that the
% filters do not reintroduce a DC component.
if ~params.keep_mean
    S_global_min = min(S_min(:));
    S_mean(:, 1) = S_global_min;
    S_median(:, 1) = S_global_min;
    S_max(:, 1) = S_global_min;
    S_min(:, 1) = S_global_min;
    S_max_min_avg(:, 1) = S_global_min;
end

% Select the spectral averaging method
switch params.spectral_averaging_method
    case 'MEAN'
        S = S_mean;
    case 'MEDIAN'
        S = S_median;
    case 'MAX'
        S = S_max;
    case 'MIN'
        S = S_min;
    case 'MAX_MIN_AVG'
        S = S_max_min_avg;
end

% Optional smoothing of the spectrum: second-order smoothness prior, negative
% values clipped (a PSD is non-negative), symmetrized (real impulse response)
if params.smooth_spectrum
    S_smoothed = zeros(size(S));
    for m = 1:N_channels
        S_smoothed(m, :) = smoothness_prior_filter_tikhonov(S(m, :), 2, params.lambda);
        I = S_smoothed(m, :) < 0;
        S_smoothed(m, I) = 0;
        S_smoothed(m, :) = (S_smoothed(m, :) + S_smoothed(m, end:-1:1)) / 2;
    end
else
    S_smoothed = S;
end

% Zero-phase impulse response at the spectral length (lag 0 first): inverse
% DFT of the square root of the PSD, so that |H|^2 equals the PSD
h0 = real(ifft(sqrt(abs(S_smoothed)), [], 2));
spec_len = size(h0, 2);
% Central taps, lags -K..K (for an even spec_len, lag spec_len/2 is split in halves between +/-)
K = floor((params.filter_len - 1) / 2);
lags = -K : K;
h0_zero = zeros(N_channels, length(lags));
inside = abs(lags) < spec_len / 2;
h0_zero(:, inside) = h0(:, mod(lags(inside), spec_len) + 1);
nyquist_lag = abs(lags) == spec_len / 2;
if any(nyquist_lag)
    h0_zero(:, nyquist_lag) = repmat(h0(:, spec_len / 2 + 1) / 2, 1, 2);
end
h0_zero = (h0_zero + h0_zero(:, end:-1:1)) / 2; % Exactly symmetric
if mod(params.filter_len, 2) == 0
    h0_zero = [zeros(N_channels, 1), h0_zero]; % The unpaired lag -filter_len/2
end

h = cell(1, N_channels);
switch params.innovation_filter_type
    case 'LINEAR_PHASE'
        for ch = 1:N_channels
            h(ch) = {h0_zero(ch, :)};
        end
    case 'MIN_PHASE'
        for ch = 1:N_channels
            % Autocorrelation of the zero-phase response, then its
            % minimum-phase spectral factor
            r = conv(h0_zero(ch, :), h0_zero(ch, end:-1:1));
            h(ch) = {firminphase(r)};
        end
    otherwise
        error('Undefined innovations filter type');
end

% Plot the results if required
if params.plot_results
    ff = params.fs * (0:params.spectral_len-1) / params.spectral_len;
    scale = 1;
    ref = 0;

    lgnd = {};
    figure
    hold on
    plot(ff - params.fs/2, fftshift(10*log10(scale*S_max) - ref), 'linewidth', 3); lgnd = cat(1, lgnd, 'Max');
    plot(ff - params.fs/2, fftshift(10*log10(scale*S_min) - ref), 'linewidth', 3); lgnd = cat(1, lgnd, 'Min');
    plot(ff - params.fs/2, fftshift(10*log10(scale*S_mean) - ref), 'linewidth', 3); lgnd = cat(1, lgnd, 'Mean');
    plot(ff - params.fs/2, fftshift(10*log10(scale*S_median) - ref), 'linewidth', 3); lgnd = cat(1, lgnd, 'Median');
    plot(ff - params.fs/2, fftshift(10*log10(scale*S_max_min_avg) - ref), 'linewidth', 3); lgnd = cat(1, lgnd, 'Min-Max Avg.');
    plot(ff - params.fs/2, fftshift(10*log10(scale*S_smoothed) - ref), 'linewidth', 3); lgnd = cat(1, lgnd, ['Smoothed ' params.spectral_averaging_method]);
    xlabel('Frequency (Hz)');
    ylabel('Magnitude response (dB)');
    legend(lgnd);
    grid
    title('Estimated spectra using different methods');
    set(gca, 'fontsize', 18)

    for ch = 1:N_channels
        [H, F] = freqz(h{ch}, 1, 'whole');

        figure
        subplot(211);
        stem(h{ch});
        grid
        xlabel('n');
        ylabel('Impulse response');
        set(gca, 'fontsize', 18)

        subplot(212)
        plot(ff, 10*log10(S_smoothed(ch, :)));
        hold on
        plot(params.fs * F/2/pi, 20*log10(abs(H)));
        grid
        legend('Data spectrum', 'Innovations filter''s squared magnitude response');
        xlabel('Frequency (Hz)');
        ylabel('Magnitude response (dB)');
        sgtitle(['Innovations filter''s impulse response in Channel ' num2str(ch)], 'fontsize', 18);
        set(gca, 'fontsize', 18)
    end
end

end

function params = DefaultParameters()
% DefaultParameters - Default design parameters (see the params input in the help).
params.spatial_filter_type = 'BY_PASS'; % 'BY_PASS', 'PCA', or 'ICA'
params.normalize_records = true;
params.keep_mean = true;
params.spectral_len = 512;
params.filter_len = 512;
params.lambda = 10000.0;
params.spectral_averaging_method = 'MEDIAN';
params.smooth_spectrum = true;
params.innovation_filter_type = 'LINEAR_PHASE'; % 'LINEAR_PHASE', 'MIN_PHASE'
params.plot_results = false;
end
