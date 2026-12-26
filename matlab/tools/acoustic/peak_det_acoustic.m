function [peak_indexes, hr, hr_smoothed, samples_sat, samples_sat_bp, samples_sat_bp_env, amp_inst, f_inst, f_inst_smoothed, f_hilbert, amp_hilbert, bw_inst] = peak_det_acoustic(samples, fs, varargin)
% peak_det_acoustic - Detects heart beats in acoustic cardiac signals (SCG, PCG, 1-D Doppler) for heart rate analysis.
%
%   Beat detector for acoustic and vibrational cardiac signals, such as
%   seismocardiograms (SCG), phonocardiograms (PCG) and one-dimensional
%   Doppler signals, where each beat appears as a burst of energy rather
%   than a sharp wave. The method has five stages:
%     1. Saturation: the zero-mean signal is passed through a soft tanh
%        saturation at tanh_saturation_ksigma times its standard deviation
%        (saturation_tanh, 'ksigma' mode), which limits impulsive artifacts
%        without creating discontinuities.
%     2. Band-pass filtering (filter_type) to keep the frequency band where
%        the beat bursts dominate:
%        'WAVELET' (default) keeps the maximal overlap discrete wavelet
%          transform (MODWT) details of levels wden_upper_level to
%          wden_lower_level and reconstructs with the inverse MODWT. Detail
%          level j spans about fs/2^(j+1) to fs/2^j Hz, so the default
%          levels (from 7 Hz and 3 Hz) keep about 2 to 8 Hz at fs = 1000 Hz.
%          This default band is the setting for SCG and 1-D Doppler type
%          signals, whose beat bursts are low-frequency vibrations. It is
%          not suited to a raw PCG, whose heart sounds have their energy
%          above about 25 Hz; for a PCG use 'CUSTOM' (see below).
%        'MATCHED' is a matched filter: the cross-correlation of the
%          saturated signal with a beat template (FIR filter with the
%          time-reversed template), scaled to the standard deviation of
%          the saturated signal, with its delay compensated.
%        'CUSTOM' applies the zero-phase filter (h_bp_b, h_bp_a) by
%          filtfilt; 'BYPASS' skips the filtering.
%        Recommended setting for a PCG: 'CUSTOM' with a band-pass of about
%          25 to 150 Hz (e.g. a 4th-order Butterworth design, see the
%          examples), the band of the heart sound envelope features of the
%          PCG segmentation of Schmidt et al. (2010), as reviewed by Liu et
%          al. (2016); fs must then exceed 300 Hz.
%     3. Power envelope: the filtered signal is squared, smoothed by
%        zero-phase moving averages of three lengths (env_avg_wlen1/2/3)
%        and square-rooted (local RMS); the geometric mean of the three
%        envelopes reinforces the peaks they share and attenuates those
%        that depend on a single window length.
%     4. Peak detection: the local maxima of the envelope at least
%        peaks_min_dist apart are found first without a prominence
%        constraint; the minimum prominence is then set to
%        peaks_prom_fraction times the median height of these peaks, and
%        the detection is repeated with it. This makes the threshold
%        relative to the typical beat amplitude of the record.
%     5. Heart rate: the beat-to-beat rate 60*fs/diff(peak_indexes) (bpm),
%        smoothed by a conditional median filter that replaces the beats
%        deviating by hr_max_jumps bpm or more from the median of the
%        2*hr_smoothing_window + 1 neighboring beats by that median.
%   Optionally, the sliding-window instantaneous amplitude, frequency and
%   bandwidth of the input (instantaneous_signal_params) and its
%   spectrogram are computed and plotted; they help design the filter for
%   a new type of signal. The default parameters are generic; they should
%   be adapted to the signal type and sampling rate.
%
% Syntax:
%   [peak_indexes, hr, hr_smoothed, samples_sat, samples_sat_bp, samples_sat_bp_env, amp_inst, f_inst, f_inst_smoothed, f_hilbert, amp_hilbert, bw_inst] = peak_det_acoustic(samples, fs)
%   [peak_indexes, hr, hr_smoothed, samples_sat, samples_sat_bp, samples_sat_bp_env] = peak_det_acoustic(samples, fs, params)
%
% Inputs:
%   samples: acoustic or vibrational cardiac signal (vector, any
%       orientation; any amplitude unit; processed as a zero-mean row vector).
%   fs: sampling frequency (Hz).
%   params (optional): structure of parameters; missing or empty fields
%       take their defaults (durations are given in seconds and converted
%       to samples internally):
%       verbose (logical): display the default values applied. Default: true.
%       plot_results (logical): plot the processing stages, the detected
%           peaks and the heart rate. Default: true.
%       plot_inst_freq (logical): plot the instantaneous amplitude and
%           frequency analysis. Default: true.
%       compute_inst_params (logical): compute the six instantaneous
%           outputs (amp_inst, ...) without plotting them (they are also
%           computed when plot_inst_freq is true). Default: false.
%       inst_params_wlen: sliding window length of the instantaneous
%           analysis (s). Default: 0.03.
%       inst_params_smoothing_wlen: segment length of the smoothness-prior
%           filter applied to the instantaneous frequency (s). Default: 3.0.
%       inst_params_smoothing_lambda: regularization factor of that
%           filter (second-order difference prior, ecg_den_seg_wise_smoother).
%           Default: 10.0.
%       tanh_saturation_ksigma: saturation level, in multiples of the
%           standard deviation of the zero-mean input. Default: 5.0.
%       plot_spectrogram (logical): plot the spectrogram of the input
%           (computationally demanding; for short segments and filter
%           design). Default: false.
%       spectrogram_wlen: spectrogram (Hamming) window length (s). Default: 0.15.
%       spectrogram_win_overlap: overlap of consecutive spectrogram
%           windows (s). Default: 0.14.
%       spectrogram_nfft: number of DFT points of the spectrogram. Default: 64.
%       filter_type: 'WAVELET', 'MATCHED', 'CUSTOM' or 'BYPASS' (see the
%           description). Default: 'WAVELET' (about 2 to 8 Hz: the SCG and
%           Doppler setting; for a PCG use 'CUSTOM' at about 25 to 150 Hz).
%           A custom filter designed for the signal type usually performs
%           better.
%       matched_filter_template: beat template of the 'MATCHED' filter
%           (vector, any orientation, not longer than the signal; required
%           for 'MATCHED'). The filter delay is compensated: an event whose
%           template sample floor(L/2) (0-based; the center for an odd
%           template length L) is at sample n gives the matched filter
%           peak at sample n (the last samples are zero-padded).
%           Default: [].
%       h_bp_b, h_bp_a: numerator and denominator coefficients of the
%           'CUSTOM' filter. Default: [].
%       wden_type: mother wavelet of the 'WAVELET' filter. Default: 'sym4'.
%       wden_upper_level, wden_lower_level: first and last MODWT detail
%           levels kept by the 'WAVELET' filter (wden_upper_level <=
%           wden_lower_level, else an error). Defaults:
%           round(log2(fs/min(7, fs/2))) and round(log2(fs/3)).
%       env_avg_wlen1, env_avg_wlen2, env_avg_wlen3: moving average
%           lengths of the power envelopes (s). Defaults: 0.13, 0.23, 0.37.
%       peaks_min_dist: minimum distance between peaks (s). Default: 0.6,
%           i.e. at most 100 beats per minute (adjust to the application).
%       peaks_prom_fraction: minimum peak prominence, as a fraction of the
%           median height of the envelope peaks. Default: 0.05.
%       hr_max_jumps: deviation from the local median (bpm) beyond which a
%           heart rate sample is replaced in hr_smoothed. Default: 20.0.
%       hr_smoothing_window: half-width of the median window of
%           hr_smoothed (beats). Default: 25.
%       plot_time_unit: time axis of the plots, 'seconds' or 'minutes'.
%           Default: 'seconds'.
%
% Outputs:
%   peak_indexes: indexes of the detected beats (1-based samples, row vector).
%   hr: beat-to-beat heart rate (bpm) at each detected beat, from the
%       interval to the previous beat; the first value repeats the second.
%       NaN for a single detected peak, empty for none.
%   hr_smoothed: hr after conditional median smoothing (bpm).
%   samples_sat: zero-mean input after tanh saturation (row vector; units of
%       the input samples).
%   samples_sat_bp: samples_sat after the selected filter (row vector; units
%       of the input samples).
%   samples_sat_bp_env: power envelope of samples_sat_bp: geometric mean
%       of the three local RMS envelopes (row vector; units of the input samples).
%   The following six outputs are computed only when plot_inst_freq or
%   compute_inst_params is true ([] otherwise); all are row vectors of the
%   signal length (see instantaneous_signal_params):
%   amp_inst: instantaneous amplitude (RMS over the sliding window; units of
%       the input samples).
%   f_inst: instantaneous mean frequency (spectral centroid over the
%       sliding window, Hz).
%   f_inst_smoothed: f_inst smoothed by the piece-wise smoothness-prior
%       (Tikhonov) filter ecg_den_seg_wise_smoother (Hz).
%   f_hilbert: instantaneous frequency of the analytic signal (Hilbert
%       transform, Hz).
%   amp_hilbert: instantaneous amplitude of the analytic signal (units of
%       the input samples).
%   bw_inst: instantaneous bandwidth (spectral standard deviation over the
%       sliding window, Hz).
%
% Requirements:
%   Signal Processing Toolbox (filtfilt, findpeaks)
%   Wavelet Toolbox (modwt, imodwt): with the default filter_type 'WAVELET'
%   Statistics and Machine Learning Toolbox, optional (via instantaneous_signal_params): only for
%     the plot_inst_freq plot
%
% Example:
%   % Default parameters ('WAVELET', about 2-8 Hz) for an SCG or 1-D Doppler
%   % signal sampled at fs = 1000 Hz:
%   [pidx, hr, hrs, sats, satbp, satbp_env] = peak_det_acoustic(scgSignal, 1000);
%
%   % Recommended setting for a PCG sampled at 2000 Hz: 4th-order
%   % Butterworth band-pass of 25-150 Hz (heart sound band, see above)
%   fs = 2000;                 % sampling frequency (Hz)
%   [b, a] = butter(4, [25 150]/(fs/2), 'bandpass');
%   params_pcg = struct('filter_type', 'CUSTOM', 'h_bp_b', b, 'h_bp_a', a, 'verbose', false);
%   [pidx, hr] = peak_det_acoustic(pcgSignal, fs, params_pcg);
%
%   % Custom band-pass filter for an SCG sampled at 100 Hz: an equiripple
%   % FIR band-pass of 5-7 Hz (stopbands below 4 Hz and above 8 Hz),
%   % designed with firpmord/firpm (or filterDesigner)
%   Fs = 100;                  % sampling frequency (Hz)
%   Fstop1 = 4.0;              % first stopband frequency (Hz)
%   Fpass1 = 5.0;              % first passband frequency (Hz)
%   Fpass2 = 7.0;              % second passband frequency (Hz)
%   Fstop2 = 8.0;              % second stopband frequency (Hz)
%   Dstop1 = 0.01;             % first stopband attenuation
%   Dpass  = 0.0057563991496;  % passband ripple
%   Dstop2 = 0.01;             % second stopband attenuation
%   dens   = 20;               % density factor
%   [N, Fo, Ao, W] = firpmord([Fstop1 Fpass1 Fpass2 Fstop2]/(Fs/2), [0 1 0], [Dstop1 Dpass Dstop2]);
%   params.h_bp_b = firpm(N, Fo, Ao, W, {dens});
%   params.h_bp_a = 1;
%   params.filter_type = 'CUSTOM';
%   params.verbose = false;
%   [pidx, hr, hrs, sats, satbp, satbp_env] = peak_det_acoustic(scgSignal, 100, params);
%
% References:
%   - Percival DB, Walden AT. Wavelet Methods for Time Series Analysis.
%     Cambridge University Press, 2000. (MODWT used by the 'WAVELET' filter)
%   - Schmidt SE, Holst-Hansen C, Graff C, Toft E, Struijk JJ. Segmentation
%     of heart sound recordings by a duration-dependent hidden Markov model.
%     Physiological Measurement, 31(4):513-529, 2010.
%     https://doi.org/10.1088/0967-3334/31/4/004
%   - Liu C, Springer D, Li Q, et al. An open access database for the
%     evaluation of heart sound algorithms. Physiological Measurement,
%     37(12):2181-2213, 2016. https://doi.org/10.1088/0967-3334/37/12/2181
%     (section 3.4: the features of Schmidt et al. in the 25-50, 50-100
%     and 100-150 Hz bands)
%
% Revision History:
%   2024: First release
%   2026: The legacy HRSmoother2 call (mode 'normal') is replaced by the
%       identical local function hr_conditional_median.
%   2026: Column-vector inputs no longer fail when plotting; a given
%       spectrogram_win_overlap is converted from seconds to samples, as
%       the default is; amp_hilbert is [] when the instantaneous outputs
%       are not computed (it was unassigned); the wavelet decomposition
%       uses wden_type, as the reconstruction does (identical for the
%       default 'sym4').
%   2026: 'MATCHED' implemented as a matched filter (time-reversed
%       template, it previously failed on an undefined variable) with
%       delay compensation; the envelopes clip the smoothed power at zero
%       before the square root (the filtfilt border extension could make
%       it negative: complex values); new params.compute_inst_params
%       computes the instantaneous outputs without plots; hr of a single
%       peak is NaN (it errored).
%   2026: Help: the default 'WAVELET' band (about 2-8 Hz) is stated as the
%       SCG/Doppler setting, with a recommended 'CUSTOM' band-pass of about
%       25-150 Hz for PCG; the default example signal is an SCG (it was
%       called a PCG). No change of behavior.
%   2026 (v5.1.0): The error for a too narrow wavelet band has an identifier
%       (peak_det_acoustic:narrowBand).
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Parameters: missing or empty fields take their defaults; durations given in seconds are
% converted to samples
if nargin > 2 && ~isempty(varargin{1})
    params = varargin{1};
else
    params = struct;
end

if ~isfield(params, 'verbose') || isempty(params.verbose)
    params.verbose = true;
end
if params.verbose, disp('displaying all default parameters in verbose mode; set params.verbose=false for silent mode'), end

if ~isfield(params, 'plot_results') || isempty(params.plot_results)
    params.plot_results = true;
    if params.verbose, disp(['params.plot_results = ', num2str(params.plot_results)]), end
end

if ~isfield(params, 'plot_inst_freq') || isempty(params.plot_inst_freq)
    params.plot_inst_freq = true;
    if params.verbose, disp(['params.plot_inst_freq = ', num2str(params.plot_inst_freq)]), end
end

if ~isfield(params, 'compute_inst_params') || isempty(params.compute_inst_params)
    params.compute_inst_params = false;
    if params.verbose, disp(['params.compute_inst_params = ', num2str(params.compute_inst_params)]), end
end

if ~isfield(params, 'inst_params_wlen') || isempty(params.inst_params_wlen)
    params.inst_params_wlen = 0.03;
    if params.verbose, disp(['params.inst_params_wlen = ', num2str(params.inst_params_wlen)]), end
end
params.inst_params_wlen = max(1, round(params.inst_params_wlen*fs)); % in samples, at least one

if ~isfield(params, 'inst_params_smoothing_wlen') || isempty(params.inst_params_smoothing_wlen)
    params.inst_params_smoothing_wlen = 3.0;
    if params.verbose, disp(['params.inst_params_smoothing_wlen = ', num2str(params.inst_params_smoothing_wlen)]), end
end
params.inst_params_smoothing_wlen = round(params.inst_params_smoothing_wlen*fs); % convert into samples

if ~isfield(params, 'inst_params_smoothing_lambda') || isempty(params.inst_params_smoothing_lambda)
    params.inst_params_smoothing_lambda = 10.0;
    if params.verbose, disp(['params.inst_params_smoothing_lambda = ', num2str(params.inst_params_smoothing_lambda)]), end
end

if ~isfield(params, 'tanh_saturation_ksigma') || isempty(params.tanh_saturation_ksigma)
    params.tanh_saturation_ksigma = 5.0;
    if params.verbose, disp(['params.tanh_saturation_ksigma = ', num2str(params.tanh_saturation_ksigma)]), end
end

if ~isfield(params, 'plot_spectrogram') || isempty(params.plot_spectrogram)
    params.plot_spectrogram = false;
    if params.verbose, disp(['params.plot_spectrogram = ', num2str(params.plot_spectrogram)]), end
end

if ~isfield(params, 'spectrogram_wlen') || isempty(params.spectrogram_wlen)
    params.spectrogram_wlen = 0.15;
    if params.verbose, disp(['params.spectrogram_wlen = ', num2str(params.spectrogram_wlen)]), end
end
params.spectrogram_wlen = round(params.spectrogram_wlen*fs); % convert into samples

if ~isfield(params, 'spectrogram_win_overlap') || isempty(params.spectrogram_win_overlap)
    params.spectrogram_win_overlap = 0.14;
    if params.verbose, disp(['params.spectrogram_win_overlap = ', num2str(params.spectrogram_win_overlap)]), end
end
params.spectrogram_win_overlap = round(params.spectrogram_win_overlap*fs); % convert into samples

if ~isfield(params, 'spectrogram_nfft') || isempty(params.spectrogram_nfft)
    params.spectrogram_nfft = 64;
    if params.verbose, disp(['params.spectrogram_nfft = ', num2str(params.spectrogram_nfft)]), end
end

if ~isfield(params, 'filter_type') || isempty(params.filter_type)
    params.filter_type = 'WAVELET';
    if params.verbose, disp(['params.filter_type = ', params.filter_type]), end
end

if ~isfield(params, 'matched_filter_template') || isempty(params.matched_filter_template)
    params.matched_filter_template = [];
    if params.verbose, disp(['params.matched_filter_template = ', num2str(params.matched_filter_template)]), end
end

if ~isfield(params, 'h_bp_b') || isempty(params.h_bp_b)
    params.h_bp_b = [];
    if params.verbose, disp(['params.h_bp_b = ', num2str(params.h_bp_b)]), end
end

if ~isfield(params, 'h_bp_a') || isempty(params.h_bp_a)
    params.h_bp_a = [];
    if params.verbose, disp(['params.h_bp_a = ', num2str(params.h_bp_a)]), end
end

if ~isfield(params, 'env_avg_wlen1') || isempty(params.env_avg_wlen1)
    params.env_avg_wlen1 = 0.13;
    if params.verbose, disp(['params.env_avg_wlen1 = ', num2str(params.env_avg_wlen1)]), end
end
params.env_avg_wlen1 = round(fs * params.env_avg_wlen1); % convert into samples

if ~isfield(params, 'env_avg_wlen2') || isempty(params.env_avg_wlen2)
    params.env_avg_wlen2 = 0.23;
    if params.verbose, disp(['params.env_avg_wlen2 = ', num2str(params.env_avg_wlen2)]), end
end
params.env_avg_wlen2 = round(fs * params.env_avg_wlen2); % convert into samples

if ~isfield(params, 'env_avg_wlen3') || isempty(params.env_avg_wlen3)
    params.env_avg_wlen3 = 0.37;
    if params.verbose, disp(['params.env_avg_wlen3 = ', num2str(params.env_avg_wlen3)]), end
end
params.env_avg_wlen3 = round(fs * params.env_avg_wlen3); % convert into samples

if ~isfield(params, 'peaks_min_dist') || isempty(params.peaks_min_dist)
    params.peaks_min_dist = 0.6;
    if params.verbose, disp(['params.peaks_min_dist = ', num2str(params.peaks_min_dist)]), end
end
params.peaks_min_dist = round(params.peaks_min_dist * fs);

if ~isfield(params, 'peaks_prom_fraction') || isempty(params.peaks_prom_fraction)
    params.peaks_prom_fraction = 0.05;
    if params.verbose, disp(['params.peaks_prom_fraction = ', num2str(params.peaks_prom_fraction)]), end
end

if ~isfield(params, 'hr_max_jumps') || isempty(params.hr_max_jumps)
    params.hr_max_jumps = 20.0;
    if params.verbose, disp(['params.hr_max_jumps = ', num2str(params.hr_max_jumps)]), end
end

if ~isfield(params, 'hr_smoothing_window') || isempty(params.hr_smoothing_window)
    params.hr_smoothing_window = 25;
    if params.verbose, disp(['params.hr_smoothing_window = ', num2str(params.hr_smoothing_window)]), end
end

if ~isfield(params, 'wden_type') || isempty(params.wden_type)
    params.wden_type = 'sym4'; % mother wavelet used for wavelet denoising
    if params.verbose, disp(['params.wden_type = ', params.wden_type]), end
end
% MODWT band of the 'WAVELET' filter: detail level j spans about fs/2^(j+1) to fs/2^j Hz, so the
% levels whose upper edge is nearest to f_high and f_low bound the kept band
if ~isfield(params, 'wden_upper_level') || isempty(params.wden_upper_level)
    f_high = min(7.0, fs/2); % upper cutoff frequency
    params.wden_upper_level = round(log2(fs/f_high)); % finest kept level (highest frequencies)
    if params.verbose, disp(['params.wden_upper_level = ', num2str(params.wden_upper_level)]), end
end
if ~isfield(params, 'wden_lower_level') || isempty(params.wden_lower_level)
    f_low = 3.0; % lower cutoff frequency
    params.wden_lower_level = round(log2(fs/f_low)); % coarsest kept level (lowest frequencies)
    if params.verbose, disp(['params.wden_lower_level = ', num2str(params.wden_lower_level)]), end
end
if params.wden_upper_level > params.wden_lower_level
    error('peak_det_acoustic:narrowBand', 'requested wavelet band too narrow, or sampling frequency is too low.')
end

if ~isfield(params, 'plot_time_unit') || isempty(params.plot_time_unit)
    params.plot_time_unit = 'seconds';
    if params.verbose, disp(['params.plot_time_unit = ', params.plot_time_unit]), end
end

% work on a zero-mean row vector (before the time axis, which uses its length)
samples = samples(:)' - mean(samples);

switch params.plot_time_unit
    case 'seconds'
        time = (0:size(samples, 2)-1)/fs;
        time_label = 'time(s)';
    case 'minutes'
        time = (0:size(samples, 2)-1)/fs/60;
        time_label = 'time(min)';
    otherwise
        error('undefined plot time unit')
end

% instantaneous amplitude, frequency and bandwidth of the input over centered (non-causal)
% rectangular windows (useful for designing custom filters)
if params.plot_inst_freq || params.compute_inst_params
    noncausal = 1;
    [amp_inst, f_inst, bw_inst, ~, ~, ~, f_hilbert, amp_hilbert] = instantaneous_signal_params(samples, fs, params.inst_params_wlen, ones(1, params.inst_params_wlen), 0, noncausal);

    % smooth the instantaneous frequency (second-order difference smoothness prior)
    f_inst_smoothed = ecg_den_seg_wise_smoother(f_inst, 2, params.inst_params_smoothing_wlen, params.inst_params_smoothing_lambda);
else
    amp_inst = [];
    f_inst = [];
    f_hilbert = [];
    amp_hilbert = [];
    bw_inst = [];
    f_inst_smoothed = [];
end

if params.plot_inst_freq
    figure
    subplot(211)
    plot(time, samples);
    hold on
    plot(time, amp_hilbert)
    plot(time, amp_inst)
    xlabel(time_label);
    ylabel('Amplitude');
    legend('Signal', 'Hilbert envelope', 'Power envelope');
    grid
    set(gca, 'fontsize', 16)
    subplot(212)
    plot(time, f_hilbert);
    hold on
    plot(time, f_inst);
    plot(time, f_inst_smoothed)
    plot(time, bw_inst)
    xlabel(time_label);
    ylabel('Frequency(Hz)');
    legend('Inst freq Hilbert', 'Inst freq', 'Inst freq smoothed', 'Inst bandwidth');
    grid
    set(gca, 'fontsize', 16)
    sgtitle('Signal vs Hilbert amplitude and instantaneous frequencies using density-based and Hilbert method');
end

if params.plot_spectrogram
    figure
    spectrogram(samples, hamming(params.spectrogram_wlen), params.spectrogram_win_overlap, params.spectrogram_nfft, fs, 'yaxis');
    title('Spectrogram');
    set(gca, 'fontsize', 16)
end

% soft-saturate the amplitude outliers at k times the standard deviation
samples_sat = saturation_tanh(samples, params.tanh_saturation_ksigma, 'ksigma');

% band-pass filtering to keep the band of the beat bursts
switch params.filter_type
    case 'BYPASS'
        samples_sat_bp = samples_sat;
    case 'WAVELET' % wavelet denoiser
        samples_sat_bp = zeros(size(samples_sat));
        % keep the MODWT details of levels wden_upper_level to wden_lower_level (the scaling
        % coefficients and the other details are zeroed) and reconstruct
        for kk = 1 : size(samples_sat, 1)
            wt = modwt(samples_sat(kk, :), params.wden_type, params.wden_lower_level);
            wtrec = zeros(size(wt));
            wtrec(params.wden_upper_level : params.wden_lower_level, :) = wt(params.wden_upper_level : params.wden_lower_level,:);
            samples_sat_bp(kk, :) = imodwt(wtrec, params.wden_type);
        end
    case 'MATCHED' % matched filter
        template = params.matched_filter_template(:)';
        if isempty(template) || length(template) > length(samples_sat)
            error('peak_det_acoustic:matchedFilter', ['filter_type ''MATCHED'' requires a ' ...
                'params.matched_filter_template no longer than the signal.']);
        end
        % FIR filter with the time-reversed template: cross-correlation with the template,
        % scaled to the standard deviation of the saturated signal
        samples_sat_match_filt = filter(fliplr(template), 1, samples_sat);
        samples_sat_match_filt = std(samples_sat)*samples_sat_match_filt./std(samples_sat_match_filt);
        % delay compensation: the output peaks L - 1 - floor(L/2) = round(L/2) - 1 samples after
        % the template sample floor(L/2) (0-based) of the matching event
        samples_sat_match_filt = samples_sat_match_filt(round(length(template)/2) : end);
        samples_sat_match_filt = cat(2, samples_sat_match_filt, zeros(1, length(samples_sat) - length(samples_sat_match_filt)));
        samples_sat_bp = samples_sat_match_filt;
    case 'CUSTOM' % any custom filter
        samples_sat_bp = filtfilt(params.h_bp_b, params.h_bp_a, samples_sat);
    otherwise
        error('Unknown preprocessing filter');
end

% local RMS envelopes: zero-phase moving average of the power over three window lengths (the
% reflected border extension of filtfilt can make the smoothed power slightly negative: clipped
% at zero before the square root)
samples_sat_bp_env1 = sqrt(max(filtfilt(ones(1, params.env_avg_wlen1), params.env_avg_wlen1, samples_sat_bp.^2), 0));
samples_sat_bp_env2 = sqrt(max(filtfilt(ones(1, params.env_avg_wlen2), params.env_avg_wlen2, samples_sat_bp.^2), 0));
samples_sat_bp_env3 = sqrt(max(filtfilt(ones(1, params.env_avg_wlen3), params.env_avg_wlen3, samples_sat_bp.^2), 0));

% geometric mean of the envelopes: reinforces the peaks common to all window lengths
samples_sat_bp_env = (samples_sat_bp_env1 .* samples_sat_bp_env2 .* samples_sat_bp_env3) .^(1/3);

% first pass: all envelope peaks at least peaks_min_dist apart, without prominence constraint
[~, peak_indexes_all_prominence] = findpeaks(samples_sat_bp_env, 'MinPeakDistance', params.peaks_min_dist);

% minimum prominence relative to the median height of these peaks (the typical beat)
peaks_priminence = params.peaks_prom_fraction * median(samples_sat_bp_env(peak_indexes_all_prominence));

% second pass with this prominence
[~, peak_indexes] = findpeaks(samples_sat_bp_env, 'MinPeakDistance', params.peaks_min_dist, 'MinPeakProminence', peaks_priminence);

% beat-to-beat heart rate (bpm); the first beat has no previous interval and repeats the second
if numel(peak_indexes) > 1
    hr = 60*fs./diff(peak_indexes); hr = cat(2, hr(1), hr);
else % no heart rate from fewer than two peaks
    hr = nan(1, numel(peak_indexes));
end

% replace the heart rate jumps by the local median
hr_smoothed = hr_conditional_median(hr, params.hr_max_jumps, params.hr_smoothing_window);

% plot results
if params.plot_results
    figure
    lgnd = {};
    hold on
    plot(time, samples); lgnd = cat(1, lgnd, 'samples');
    plot(time, samples_sat); lgnd = cat(1, lgnd, 'samples_sat');
    plot(time, samples_sat_bp); lgnd = cat(1, lgnd, 'samples_sat_bp');
    plot(time, samples_sat_bp_env); lgnd = cat(1, lgnd, 'samples_sat_bp_env');
    plot(time(peak_indexes), samples_sat_bp_env(peak_indexes), 'o', 'markersize', 18); lgnd = cat(1, lgnd, 'peak_indexes');
    legend(lgnd, 'interpreter', 'none');
    grid
    xlabel(time_label);
    ylabel('Amplitude');
    title('Input vs processed signals');
    set(gca, 'fontsize', 16);

    figure
    hold on
    plot(time(peak_indexes), hr);
    plot(time(peak_indexes), hr_smoothed);
    grid
    xlabel(time_label);
    ylabel('Heart rate (bpm)');
    legend('Raw HR', 'Smoothed HR');
    title('Raw and smoothed heart rate time-series');
    set(gca, 'fontsize', 16);
end

function y = hr_conditional_median(x, max_jump, wlen)
% hr_conditional_median - Conditional median smoothing of a heart rate series
% (the legacy HRSmoother2, 'normal' mode). The median of each sample's
% neighborhood [n - wlen, n + wlen] (truncated at the ends) is computed;
% samples deviating from it by max_jump or more are replaced by it, the
% others are kept, so isolated detection errors are corrected without
% smoothing genuine heart rate changes. NaN samples propagate to the
% medians of their neighborhood.
T = length(x);
x_med = zeros(1, T);
for j = 1 : T
    index = max(j - wlen, 1) : min(j + wlen, T);
    x_med(j) = median(x(index));
end
y = x;
J = find(abs(x - x_med) >= max_jump);
y(J) = x_med(J);
