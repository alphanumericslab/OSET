function [h, H2] = equalizer_filter_design(Sx, Sy, params)
% equalizer_filter_design - Designs an FIR equalizer that gives a signal of power spectrum Sx the target power spectrum Sy.
%
%   A signal x of power spectral density (PSD) Sx filtered by h has the
%   PSD |H|^2*Sx, so the equalizer that maps Sx onto a target PSD Sy has
%   the squared magnitude response H2 = Sy/Sx (e.g. to give the recordings
%   of one device or database the spectrum of another, before training or
%   comparing algorithms across them). The design steps are:
%   1. Optional smoothing of Sx and Sy (smooth_spectrum): a conditional
%      median filter over a circular window of smooth_wlen bins (the DFT
%      bins are periodic, so the window wraps around DC and fs/2): a bin
%      whose value differs from the window median by more than
%      smooth_threshold times that median is replaced by the median; the
%      other bins are kept. The threshold is relative to the local level,
%      so the result does not depend on the units or the scale of the
%      spectra (narrow lines such as the mains are removed, the estimation
%      noise of an averaged Welch spectrum is kept).
%   2. Both spectra are made conjugate-symmetric (S(k) averaged with
%      S(N-k), k = 0..N-1, DC unchanged), so that the filter is real.
%   3. Sx is floored at epsilon*max(Sx) (a zero source bin would give an
%      infinite gain) and H2 = Sy./Sx.
%   4. Linear-phase filter: the zero-phase impulse response is the N-point
%      inverse DFT of sqrt(H2); its central taps, lags -K..K with
%      K = floor((filter_len - 1)/2), are kept (the impulse response, not
%      the spectrum, is truncated). Minimum-phase filter: the spectral
%      factor (firminphase) of the autocorrelation of that response, which
%      has the same magnitude response.
%
% Syntax:
%   [h, H2] = equalizer_filter_design(Sx, Sy)
%   [h, H2] = equalizer_filter_design(Sx, Sy, params)
%
% Inputs:
%   Sx: Source PSD (vector of N bins, row or column), two-sided in DFT
%       order (bin k at frequency k*fs/N, k = 0..N-1, as given by
%       pwelch(..., 'twosided') or abs(fft(x)).^2), in any power unit
%       (e.g. mV^2/Hz); finite and non-negative, not all zero.
%   Sy: Target PSD (same length and order as Sx). Sx and Sy should be in
%       the same unit, so that H2 and h are dimensionless; otherwise h
%       carries the square root of the unit ratio.
%   params: (optional) structure with the following fields; missing or
%       empty fields take the defaults:
%       filter_len: number of filter taps (default 512). The filter keeps
%           the lags -K..K, K = floor((filter_len - 1)/2), of the
%           zero-phase response: truncated when filter_len < N (the
%           response is then the target smoothed over about fs/filter_len
%           Hz), zero beyond lag N/2 when filter_len > N (for an even N the
%           lag N/2 is split in halves between +/-). For an even filter_len
%           the first tap (lag -filter_len/2, with no symmetric
%           counterpart) is zero, so the response is symmetric about tap
%           filter_len/2 + 1. In 'MIN_PHASE' mode filter_len must be odd
%           (an even value is incremented with a warning).
%       smooth_spectrum: true (default)/false - smooth Sx and Sy (step 1).
%       smooth_wlen: window of the smoothing (bins, odd; an even value is
%           incremented with a warning). Default: 7 (the original window).
%       smooth_threshold: relative deviation from the window median above
%           which a bin is replaced (dimensionless; 1 replaces the bins
%           above twice the local median). Default: 1.
%       epsilon: floor of Sx relative to its maximum (dimensionless,
%           >= 0; the gain sqrt(H2) is then at most
%           sqrt(max(Sy)/(epsilon*max(Sx)))). Default: eps (numerical
%           zeros only).
%       innovation_filter_type: 'LINEAR_PHASE' (default) or 'MIN_PHASE'.
%           'MIN_PHASE' needs firminphase (DSP System Toolbox) and is slow
%           for long filters.
%       fs: sampling frequency (Hz), used in the plots only; required with
%           plot_results (no default: error equalizer_filter_design:fs).
%           The design itself works on the DFT bins and needs no fs.
%       plot_results: true/false (default) - plot the spectra, H2 and the
%           filter.
%
% Outputs:
%   h: Equalizer impulse response, 1 x filter_len (1 x (filter_len + 1)
%       for an even filter_len in 'MIN_PHASE' mode). The linear-phase
%       filter delays the signal by (filter_len - 1)/2 samples for an odd
%       filter_len, filter_len/2 for an even one.
%   H2: Equalizer squared magnitude response Sy./Sx after the smoothing,
%       symmetrization and floor (1 x N, DFT order, dimensionless when Sx
%       and Sy share a unit).
%
% Requirements:
%   Signal Processing Toolbox, optional (freqz): only for plot_results
%   DSP System Toolbox, optional (firminphase): only for 'MIN_PHASE' filters
%
% Notes:
%   - An error is raised for spectra of different lengths, with negative,
%     NaN or Inf values, or an all-zero Sx, and for an unknown filter type.
%   - The former input lambda (Tikhonov smoothing factor) had no effect
%     (its smoothing was disabled) and was removed; a given lambda gives a
%     warning.
%   - With filter_len = N (odd) and no smoothing, |H| equals sqrt(H2) at
%     the DFT bins.
%
% Example:
%   % Equalize a single-lead ECG to the median spectrum of a 15-lead record
%   % (fs = 1 kHz, Welch spectra of 3 s windows, 101-tap linear-phase filter)
%   fs = 1000; nfft = 3000; win = hamming(nfft); nov = 2750;
%   Sx = pwelch(x, win, nov, nfft, fs, 'twosided');
%   Sy = median(pwelch(Y', win, nov, nfft, fs, 'twosided'), 2);
%   h = equalizer_filter_design(Sx, Sy, struct('filter_len', 101, 'fs', fs));
%   x_eq = filter(h, 1, x); % delayed by 50 samples
%   % See examples/generic/example_equalizer_filter_design.m
%
% References:
%   A. Papoulis and S. U. Pillai (2002). Probability, Random Variables and
%       Stochastic Processes, 4th ed., McGraw-Hill (linear systems with
%       stochastic inputs; spectral factorization).
%
% Revision History:
%   2025: First release
%   2026: flipud -> fliplr (flipud was a no-op on the row vectors used
%       here, so no symmetrization took place); moved to under-development;
%       plot_results defaults to false
%   2026: Fixes: the impulse response is the N-point inverse DFT of sqrt(H2), of which
%       the central filter_len taps are kept (the filter_len-point inverse
%       DFT truncated or zero-padded the spectrum); for an even filter_len
%       the unpaired tap is zero (the flip-average paired lag l with -l - 1,
%       a cos(w/2) factor and a null at fs/2), and 'MIN_PHASE' makes it odd;
%       the spectra are mirrored circularly, S(k) with S(N-k) (fliplr paired
%       k with N-1-k); the smoothing parameters are inputs (smooth_wlen,
%       smooth_threshold) with a threshold relative to the local median
%       and a circular window (the absolute threshold 0.05 made the result
%       depend on the units of the spectra); Sx is floored at
%       epsilon*max(Sx) with or without smoothing (a zero bin gave Inf/NaN
%       taps without smoothing); the unused lambda input is removed; input
%       checks. Moved to the toolbox (generic/filters)
%   2026: params.fs has no default (was 1): it is required with
%       plot_results, the only use of fs (the design is unchanged).
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2025-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Default parameters; missing or empty fields take the defaults
def = DefaultParameters();
if nargin < 3 || isempty(params)
    params = struct();
end
if isfield(params, 'lambda')
    warning('equalizer_filter_design:lambda', 'equalizer_filter_design: params.lambda has no effect (removed in 2026; the smoothing is set by smooth_wlen and smooth_threshold)');
end
fields_def = fieldnames(def);
for k = 1 : numel(fields_def)
    f = fields_def{k};
    if ~isfield(params, f) || isempty(params.(f))
        params.(f) = def.(f);
    end
end

% Input checks
Sx = Sx(:)'; % row vectors
Sy = Sy(:)';
if length(Sx) ~= length(Sy)
    error('equalizer_filter_design:length', 'Sx and Sy must have the same length.');
end
if any(~isfinite([Sx, Sy])) || any([Sx, Sy] < 0)
    error('equalizer_filter_design:spectra', 'Sx and Sy must be finite and non-negative (power spectra).');
end
if max(Sx) <= 0
    error('equalizer_filter_design:zeroSx', 'Sx is all zero.');
end
if ~isscalar(params.filter_len) || params.filter_len < 1 || params.filter_len ~= round(params.filter_len)
    error('equalizer_filter_design:filterLen', 'filter_len must be a positive integer.');
end
filter_type = upper(params.innovation_filter_type);
if ~any(strcmp(filter_type, {'LINEAR_PHASE', 'MIN_PHASE'}))
    error('equalizer_filter_design:filterType', 'Undefined innovation filter type: %s', params.innovation_filter_type);
end
filter_len = params.filter_len;
if mod(filter_len, 2) == 0 && strcmp(filter_type, 'MIN_PHASE')
    filter_len = filter_len + 1;
    warning('equalizer_filter_design:oddLength', 'Filter length needs to be odd in minimum-phase mode. New filter length: %d', filter_len);
end
N = length(Sx);

% 1. Optional smoothing: conditional median filter, circular window, relative threshold
if params.smooth_spectrum
    wlen = params.smooth_wlen;
    if mod(wlen, 2) == 0
        wlen = wlen + 1;
        warning('equalizer_filter_design:smoothWlen', 'smooth_wlen needs to be odd, increasing it by 1');
    end
    Sx_smoothed = conditional_median_circular(Sx, wlen, params.smooth_threshold);
    Sy_smoothed = conditional_median_circular(Sy, wlen, params.smooth_threshold);
else
    Sx_smoothed = Sx;
    Sy_smoothed = Sy;
end

% 2. Conjugate symmetry: bin k averaged with bin N-k (DC unchanged)
mirror = [1, N:-1:2];
Sx_smoothed = (Sx_smoothed + Sx_smoothed(mirror)) / 2;
Sy_smoothed = (Sy_smoothed + Sy_smoothed(mirror)) / 2;

% 3. Floor of the source spectrum, relative to its maximum, and the squared magnitude response
floor_level = params.epsilon * max(Sx_smoothed);
Sx_smoothed(Sx_smoothed < floor_level) = floor_level;
H2 = Sy_smoothed ./ Sx_smoothed;

% 4. Zero-phase impulse response at N points (lag 0 first), then its central taps, lags -K..K
h0 = real(ifft(sqrt(H2)));
K = floor((filter_len - 1) / 2);
lags = -K : K;
h0_zero = zeros(1, length(lags));
inside = abs(lags) < N / 2;
h0_zero(inside) = h0(mod(lags(inside), N) + 1);
nyquist_lag = abs(lags) == N / 2; % even N: lag N/2 split in halves between +/-
if any(nyquist_lag)
    h0_zero(nyquist_lag) = h0(N / 2 + 1) / 2;
end
h0_zero = (h0_zero + h0_zero(end:-1:1)) / 2; % exactly symmetric
if mod(filter_len, 2) == 0
    h0_zero = [0, h0_zero]; % the unpaired lag -filter_len/2
end

switch filter_type
    case 'LINEAR_PHASE'
        h = h0_zero;
    case 'MIN_PHASE'
        % Autocorrelation of the zero-phase response, then its minimum-phase spectral factor
        r = conv(h0_zero, h0_zero(end:-1:1));
        h = firminphase(r);
end

% Optional plots
if params.plot_results
    if ~(isnumeric(params.fs) && isscalar(params.fs) && isfinite(params.fs) && params.fs > 0)
        error('equalizer_filter_design:fs', 'params.fs (the sampling frequency, in Hz) is required with plot_results');
    end
    ff = params.fs * (0 : N - 1) / N - params.fs / 2;
    figure
    subplot(1, 2, 1)
    lgnd = {};
    plot(ff, fftshift(10*log10(Sx)), 'linewidth', 3); hold on; lgnd{end+1} = 'Sx';
    plot(ff, fftshift(10*log10(Sx_smoothed)), 'linewidth', 2); lgnd{end+1} = 'Sx_smoothed';
    plot(ff, fftshift(10*log10(Sy)), 'linewidth', 3); lgnd{end+1} = 'Sy';
    plot(ff, fftshift(10*log10(Sy_smoothed)), 'linewidth', 2); lgnd{end+1} = 'Sy_smoothed';
    plot(ff, fftshift(10*log10(H2)), 'linewidth', 3); lgnd{end+1} = 'H^2';
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    legend(lgnd, 'interpreter', 'none')
    grid on
    title('Source (Sx) and target (Sy) spectra and equalizer squared magnitude (H^2)');
    subplot(1, 2, 2)
    stem(h, 'filled'); grid on
    xlabel('n'); ylabel('Impulse response');

    figure
    freqz(h, 1, 1000, 'whole', params.fs);
end
end

function S_out = conditional_median_circular(S, wlen, threshold)
% conditional_median_circular - Replaces the bins that differ from the
% median of their circular window of wlen bins (odd) by more than
% threshold times that median by the median.
N = length(S);
hw = (wlen - 1) / 2;
idx = mod(-hw : N - 1 + hw, N) + 1; % circular extension (DFT bins are periodic)
m = movmedian(S(idx), wlen, 'Endpoints', 'discard');
S_out = S;
outliers = abs(S - m) > threshold * m;
S_out(outliers) = m(outliers);
end

function params = DefaultParameters()
% DefaultParameters - Default design parameters (see the params input in the help).
params.filter_len = 512;
params.smooth_spectrum = true;
params.smooth_wlen = 7; % bins
params.smooth_threshold = 1; % relative to the local median
params.epsilon = eps; % relative to max(Sx)
params.innovation_filter_type = 'LINEAR_PHASE'; % 'LINEAR_PHASE', 'MIN_PHASE'
params.fs = []; % Hz, plots only; no default: required with plot_results
params.plot_results = false;
end
