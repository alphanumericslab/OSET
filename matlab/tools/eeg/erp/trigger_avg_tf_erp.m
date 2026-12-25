function [erp_tf, synch_eeg, trigger_time_sec, time_vec, freq_vec, varargout] = trigger_avg_tf_erp(eeg, fs, onset_time, varargin)
% trigger_avg_tf_erp - Trigger-averaged time-frequency power map of the EEG around the movement onset (STFT, CWT or narrow-band channels).
%
%   Time-frequency counterpart of trigger_avg_erp: the event-related power
%   changes (ERD/ERS) of all the EEG rhythms at once [1, 2]. The trials are
%   aligned on their movement onsets (trigger_synch); a time-frequency power
%   map of every trial is computed by one of three methods and averaged
%   over the trials. Averaging the power (rather than the complex
%   transform) keeps the activity that is not phase-locked to the onset
%   (induced activity) together with the evoked activity.
%   'STFT': short-time Fourier transform (spectrogram, Hamming window of
%       stft_window seconds, hop stft_window - stft_overlap, DFT step about
%       stft_freq_step Hz); the map is the average of |S|.^2. Fixed
%       time-frequency resolution, set by the window.
%   'CWT': continuous wavelet transform with the analytic Morlet wavelet
%       (omega0 = 6, as MATLAB's 'amor'), center frequencies
%       cwt_freq_limits(1)*2.^((0:J)/cwt_voices_per_octave) up to
%       cwt_freq_limits(2); the map is the average of |W|.^2. Constant
%       relative bandwidth: fine time resolution at high frequencies, fine
%       frequency resolution at low frequencies (see Notes).
%   'NBCH': narrow-band channels: band-pass filters of 4 Hz bandwidth
%       centered at 1, 2, ..., 40 Hz (bp_filter_complex_ma, order 10); the
%       map is the average of the squared outputs, smoothed in time by two
%       cascaded moving averages (baseline_windows), as trigger_avg_erp for
%       one band.
%
% Syntax:
%   [erp_tf, synch_eeg, trigger_time_sec, time_vec, freq_vec] = trigger_avg_tf_erp(eeg, fs, onset_time)
%   [erp_tf, synch_eeg, trigger_time_sec, time_vec, freq_vec, synch_emg] = trigger_avg_tf_erp(eeg, fs, onset_time, duration, method, emg)
%   [...] = trigger_avg_tf_erp(eeg, fs, onset_time, duration, method, emg, stft_window, stft_overlap,
%       stft_freq_step, baseline_windows, cwt_freq_limits, cwt_voices_per_octave)
%
% Inputs:
%   eeg: Cell array of the trials, each a vector of the EEG channel of
%       interest (any amplitude unit).
%   fs: Sampling frequency (Hz); need not be an integer.
%   onset_time: Vector of the onset times (s from the start of each trial),
%       one per trial (see trigger_synch; a NaN onset skips its trial).
%   duration (optional): Duration kept after the onset (s). Default: 2.
%   method (optional): 'STFT', 'CWT' or 'NBCH'. Default: 'STFT'.
%   emg (optional): Cell array of the trials of the EMG channel of interest,
%       synchronized like eeg (any amplitude unit). Default: {} (no EMG).
%   stft_window (optional, 'STFT'): Hamming window length (s); round(
%       stft_window*fs) samples. Default: 1024/2048 = 0.5 s (the 1024
%       samples tuned for 2048 Hz).
%   stft_overlap (optional, 'STFT'): Overlap of consecutive windows (s,
%       0 <= stft_overlap < stft_window). Default: 1020/2048 s, a hop of 4
%       samples at 2048 Hz. The hop is converted to samples,
%       max(1, round((stft_window - stft_overlap)*fs)), and the overlap is
%       the window minus the hop (a rounded overlap could equal the window
%       at low rates).
%   stft_freq_step (optional, 'STFT'): DFT frequency step (Hz). Default: 1
%       (the 2048-point DFT at 2048 Hz). The DFT length is
%       max(round(fs/stft_freq_step), window samples): never shorter than the
%       window, so the step is finer for windows longer than
%       1/stft_freq_step.
%   baseline_windows (optional, 'NBCH'): Lengths (s) of the two moving
%       averages that smooth the band power, [first second] (a scalar is
%       used for both). Default: [500 500]/2048 s, i.e. 244 ms each.
%   cwt_freq_limits (optional, 'CWT'): [lowest highest] wavelet center
%       frequency (Hz), 0 < lowest < highest < fs/2. Default: [1 40], the
%       range of 'NBCH'.
%   cwt_voices_per_octave (optional, 'CWT'): Number of center frequencies
%       per octave, a positive integer. Default: 10.
%   Optional inputs not specified must be given as [] (duration, method and
%   emg, then any of the trailing inputs). The window lengths must be
%   positive, finite and cover at least one sample (window*fs >= 1; errors
%   trigger_avg_tf_erp:badWindow and trigger_avg_tf_erp:shortWindow);
%   invalid values raise trigger_avg_tf_erp:badOverlap, :badFreqStep,
%   :badFreqLimits (checked against fs/2 for 'CWT' only) or :badVoices;
%   trials shorter than the STFT window raise
%   trigger_avg_tf_erp:shortTrial.
%
% Outputs:
%   erp_tf: Time-frequency power map averaged over the trials,
%       frequencies x times (real; squared units of eeg).
%   synch_eeg: Cell array of the synchronized EEG trials (trigger_synch; units
%       of eeg).
%   trigger_time_sec: Onset time on the synchronized axis (s).
%   time_vec: Time vector (s): the STFT segment centers from the start of
%       the synchronized trials ('STFT'), or (1:N)/fs from trigger_synch
%       ('CWT', 'NBCH'), with the onsets at trigger_time_sec.
%   freq_vec: Frequencies (Hz): the DFT bins from 0 to fs/2 ('STFT',
%       column), the wavelet center frequencies ('CWT', ascending, column),
%       1:40 ('NBCH', row).
%   synch_emg: Cell array of the synchronized EMG trials (units of emg; when
%       emg is given).
%
% Requirements:
%   Signal Processing Toolbox, optional (spectrogram, hamming): only for method 'STFT'
%
% Notes:
%   - 'STFT': the evoked (phase-locked) map alone is the spectrogram of the
%     trial average (the STFT is linear): abs(spectrogram(mean(ensemble, 1),
%     ...)).^2, with ensemble the trials of synch_eeg (cell2mat).
%   - 'CWT' is computed as an FFT-domain filterbank (no toolbox needed; the
%     Python version computes the same transform): the trial, extended by
%     its mirror image ([x, fliplr(x)], so that the transform is not
%     affected by a jump between the ends), is multiplied in the frequency
%     domain by psihat(f) = 2*exp(-(omega0*(f/fc - 1)).^2/2) for
%     0 < f < fs/2 (zero otherwise), for each center frequency fc; the first
%     N samples are kept. The peak gain 2 on the positive frequencies (L1
%     normalization) gives |W| = A for a sinusoid A*cos(2*pi*fc*t), at every
%     scale. The time resolution (standard deviation of the wavelet
%     envelope) is omega0/(2*pi*fc), about 0.95 s at 1 Hz and 24 ms at
%     40 Hz; the bandwidth (standard deviation of psihat) is fc/omega0.
%   - 'NBCH': the 4-Hz bands centered at 1 and 2 Hz extend below 0 Hz, so
%     their power includes the slow baseline of the trials.
%
% Example:
%   % Beta and alpha ERD/ERS map of 20 trials at 512 Hz, 2 s after the
%   % onsets, by the Morlet CWT from 4 to 40 Hz
%   [P, ~, t_on, t, f] = trigger_avg_tf_erp(eeg, 512, onset_time, 2, 'CWT', [], ...
%       [], [], [], [], [4 40], 10);
%   imagesc(t - t_on, f, 10*log10(P)); axis xy; xlabel('time from onset (s)'); ylabel('Hz');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862), where it was
%      named trigger_avg_TF_erp. Migrated into OSET in 2026 with these
%      changes: snake_case name (trigger_avg_TF_erp remains as a deprecated
%      MATLAB wrapper); calls baseline_sliding_window_twice and
%      bp_filter_complex_ma (it had local copies of BaseLine2 and
%      BPFilter5); the method check that made every call fail fixed;
%      onset_time may be a vector; window lengths are inputs in seconds;
%      'STFT' averages the power |S|.^2 (it averaged S); 'CWT' on an
%      analytic Morlet filterbank (the legacy cwt syntax was removed from
%      MATLAB); time_vec common to all trials; Python port. Details under
%      Revision History.
%
% References:
%   [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal
%       Processing: an ERP and functional connectivity MATLAB toolbox - User
%       Guide, Version 1.0," arXiv:1907.02862, 2019.
%   [2] G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG
%       synchronization and desynchronization: basic principles," Clinical
%       Neurophysiology, vol. 110, no. 11, pp. 1842-1857, 1999.
%       https://doi.org/10.1016/s1388-2457(99)00141-8
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET as trigger_avg_tf_erp (formerly
%       trigger_avg_TF_erp; the old name is a deprecated wrapper);
%       baseline_sliding_window_twice instead of the local copy of BaseLine2
%       and bp_filter_complex_ma instead of the local copy of BPFilter5
%       (identical for even window lengths, as the defaults at 2048 Hz).
%       Fixed: the method check tested an undefined variable (freq_band), so
%       every call failed; onset_time may be a vector (one onset per trial,
%       as documented); the synch_emg output is the cell array of all trials.
%   2026: Window lengths are inputs in seconds (stft_window, stft_overlap,
%       stft_freq_step, baseline_windows), with the former samples at
%       2048 Hz as defaults (identical windows at 2048 Hz); trials shorter
%       than the STFT window are an error (spectrogram failed). 'STFT'
%       averages the power |S|.^2 over the trials (was the complex S, which
%       keeps only the phase-locked activity and gave a complex map). 'CWT'
%       ported from the removed legacy cwt syntax (db45 scales) to an
%       analytic Morlet filterbank with a frequency grid (cwt_freq_limits,
%       cwt_voices_per_octave), averaging |W|.^2. time_vec from
%       trigger_synch is (1:N)/fs, common to all trials (was the sample
%       numbers of the last trial / fs).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none, or duration, method and emg followed by any of the trailing inputs
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    duration = 2;
    method = 'STFT';
    emg = {};
elseif nargin > 3
    if size(varargin, 2) < 3 || size(varargin, 2) > 9
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            duration = 2;
        else
            duration = varargin{1};
        end
        if isempty(varargin{2})
            method = 'STFT';
        else
            method = varargin{2};
        end
        if isempty(varargin{3})
            emg = {};
        else
            emg = varargin{3};
        end
    end
end
% window lengths (seconds) and frequency grids; the defaults are the samples tuned for 2048 Hz;
% a given non-empty trailing input replaces its default
opts = {1024/2048, 1020/2048, 1, [500 500]/2048, [1 40], 10};
for k = 4:numel(varargin)
    if ~isempty(varargin{k})
        opts{k - 3} = varargin{k};
    end
end
[stft_window, stft_overlap, stft_freq_step, baseline_windows, cwt_freq_limits, cwt_voices_per_octave] = opts{:};
if (~(iscell(eeg) && iscell(emg)))
    error('***input EEG/EMG data have to be stored in a cell with each array correspond to one trial***')
end
if (~(isscalar(fs) && isscalar(duration) && isvector(onset_time)))
    error('***specified sampling frequency and duration have to be scalars***')
end
if ~ischar(method)
    error('***specified time-frequency representation method have to be a string; avaiable options: <STFT> <CWT> <NBCH>***')
else
    if(~(strcmp(method, 'STFT') || strcmp(method, 'CWT') || strcmp(method, 'NBCH')))
        error('***typo in your specified time-frequency representation method string***')
    end
end

% window lengths in samples and checks of the method parameters
nwin = window_samples(stft_window, fs, 'stft_window', 1);
if ~(isnumeric(stft_overlap) && isreal(stft_overlap) && isscalar(stft_overlap) && isfinite(stft_overlap) ...
        && stft_overlap >= 0 && stft_overlap < stft_window)
    error('trigger_avg_tf_erp:badOverlap', 'stft_overlap must be a finite length (seconds) from 0 to less than stft_window');
end
hop = max(1, round((stft_window - stft_overlap)*fs)); % at least one sample
noverlap = nwin - hop;
if ~(isnumeric(stft_freq_step) && isreal(stft_freq_step) && isscalar(stft_freq_step) && isfinite(stft_freq_step) && stft_freq_step > 0)
    error('trigger_avg_tf_erp:badFreqStep', 'stft_freq_step must be a positive finite frequency (Hz)');
end
nfft = max(round(fs/stft_freq_step), nwin); % never shorter than the window (no wrapping)
L = window_samples(baseline_windows, fs, 'baseline_windows', 2);
if ~(isnumeric(cwt_freq_limits) && isreal(cwt_freq_limits) && numel(cwt_freq_limits) == 2 && all(isfinite(cwt_freq_limits)) ...
        && cwt_freq_limits(1) > 0 && cwt_freq_limits(1) < cwt_freq_limits(2) && (cwt_freq_limits(2) < fs/2 || ~strcmp(method, 'CWT')))
    error('trigger_avg_tf_erp:badFreqLimits', 'cwt_freq_limits must be [lowest highest] with 0 < lowest < highest < fs/2 (Hz)');
end
if ~(isnumeric(cwt_voices_per_octave) && isscalar(cwt_voices_per_octave) && isfinite(cwt_voices_per_octave) ...
        && cwt_voices_per_octave >= 1 && cwt_voices_per_octave == round(cwt_voices_per_octave))
    error('trigger_avg_tf_erp:badVoices', 'cwt_voices_per_octave must be a positive integer');
end

% align the trials on their onsets
if isempty(emg)
    [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec] = trigger_synch(eeg, fs, onset_time, duration, emg);
else
    [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec, synch_emg] = trigger_synch(eeg, fs, onset_time, duration, emg);
    varargout = {synch_emg};
end
[M, N] = size(ensemble_eeg);

% time-frequency power of every trial, averaged over the trials
if (strcmp(method, 'STFT'))
    % T/F using STFT method: power averaged over the trials
    if N < nwin
        error('trigger_avg_tf_erp:shortTrial', ...
            'the synchronized trials (%d samples) are shorter than the STFT window (%d samples)', N, nwin);
    end
    window = hamming(nwin);     % stft_window (0.5 s by default)
    erp_tf_all = cell(1, M);
    for i=1:M
        [erp_tf_all{i}, freq_vec, time_vec] = spectrogram(ensemble_eeg(i, :), window, noverlap, nfft, fs);
    end
    erp_tf = zeros(size(erp_tf_all{1}));
    for j=1:M
        erp_tf = erp_tf + abs(erp_tf_all{j}).^2;
    end
    erp_tf = erp_tf/M;

elseif (strcmp(method, 'CWT'))
    % T/F using CWT method (analytic Morlet filterbank): power averaged over the trials
    [erp_tf, freq_vec] = morlet_power(ensemble_eeg, fs, cwt_freq_limits, cwt_voices_per_octave);

elseif (strcmp(method, 'NBCH'))
    % T/F using NBCH method: squared outputs of 4-Hz band-pass filters at 1, ..., 40 Hz
    f0 = 1:40;          % frequency range of interest
    bw = 4;             % filter bandwidth
    CIC_ord = 10;       % CIC filter order
    bp_filtered_ens = cell(1, M);
    for k=1:M
        for i=1:f0(end)
            bp_filtered_ens{k}(i, :) = bp_filter_complex_ma(ensemble_eeg(k, :) , f0(i)/fs, bw/fs, CIC_ord);
        end
        bp_filtered_ens{k} = bp_filtered_ens{k}.^2;
    end
    % average over the trials of the band power
    erp_tf_pow = zeros(f0(end), N);
    for j=1:f0(end)
        erp_pow_sum = zeros(1, N);
        for c=1:M
            erp_pow_sum = erp_pow_sum + bp_filtered_ens{c}(j, :);
           erp_tf_pow(j, :) = erp_pow_sum;
        end
    end
    erp_tf_pow = erp_tf_pow/M;

    approach = 'mn';
    % L: baseline_windows in samples (244 ms each by default)
    erp_tf = baseline_sliding_window_twice(erp_tf_pow, L(1), L(2), approach);
    freq_vec = f0; % frequency vector

end

end

function L = window_samples(w, fs, name, n)
% window_samples - Window lengths in samples.
%   w (seconds) holds n lengths, or one length for all when n = 2; each
%   must be positive and finite (error trigger_avg_tf_erp:badWindow) and
%   cover at least one sample (trigger_avg_tf_erp:shortWindow). Returns the
%   1 x n vector round(w*fs) (name labels the input in the error messages).
if ~(isnumeric(w) && isreal(w) && any(numel(w) == unique([1 n])) && all(isfinite(w(:))) && all(w(:) > 0))
    error('trigger_avg_tf_erp:badWindow', '%s must be %d positive finite length(s) (seconds)', name, n);
end
if any(w(:)*fs < 1)
    error('trigger_avg_tf_erp:shortWindow', '%s is shorter than one sample at fs = %g Hz', name, fs);
end
L = round(w(:)'*fs) .* ones(1, n);
end

function [P, fc] = morlet_power(X, fs, flim, nv)
% morlet_power - Analytic Morlet CWT power of the rows of X, averaged over the rows.
%   The center frequencies fc (column, Hz) are flim(1)*2.^((0:J)/nv) up to
%   flim(2). Each row (a trial of N samples) is extended by its mirror image
%   to 2N samples, so that the circular FFT convolution sees no jump between
%   the ends; its DFT is multiplied by the analytic Morlet response
%   2*exp(-(omega0*(f/fc - 1)).^2/2) on 0 < f < fs/2 (zero elsewhere: the
%   wavelet is analytic), and the inverse DFT gives the complex wavelet
%   coefficients, of which the first N samples are kept. The peak gain 2
%   (L1 normalization) gives |W| = A for a sinusoid of amplitude A at fc.
%   P (frequencies x N) is the average of |W|.^2 over the rows.
omega0 = 6; % Morlet center parameter (MATLAB's 'amor')
[M, N] = size(X);
J = floor(nv*log2(flim(2)/flim(1)));
fc = flim(1)*2.^((0:J)'/nv); % center frequencies (Hz), ascending
Ne = 2*N;
F = fft([X, fliplr(X)], [], 2); % mirror extension
k = 0:Ne-1;
f = k*fs/Ne; % bin frequencies (Hz)
pos = k > 0 & 2*k < Ne; % 0 < f < fs/2
P = zeros(J + 1, N);
for j = 1:J + 1
    % analytic Morlet response of center frequency fc(j), then the coefficients of all rows
    psihat = zeros(1, Ne);
    psihat(pos) = 2*exp(-(omega0*(f(pos)/fc(j) - 1)).^2/2);
    W = ifft(F .* psihat, [], 2);
    P(j, :) = sum(abs(W(:, 1:N)).^2, 1)/M;
end
end
