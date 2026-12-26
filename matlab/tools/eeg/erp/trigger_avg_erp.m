function [erp, synch_eeg, trigger_time_sec, time_vec, varargout] = trigger_avg_erp(eeg, fs, freq_band, onset_time, varargin)
% trigger_avg_erp - Trigger-averaged ERP time course (band power) of an EEG rhythm around the movement onset.
%
%   Estimates the time course of the power of an EEG rhythm around a
%   movement, the usual input of the ERD/ERS analysis (erp_quantification)
%   [1, 2]. The trials are aligned on their movement onsets
%   (trigger_synch), band-pass filtered in the chosen EEG band
%   (bp_filter_complex_ma, order 5), squared (instantaneous power) and
%   averaged over the trials; the average is smoothed by two cascaded moving
%   averages (baseline_sliding_window_twice, baseline_windows). Averaging
%   the power rather than the signal keeps the activity that is not
%   phase-locked to the onset (induced activity), which a plain average of
%   the trials would cancel. The bands are delta 1-4 Hz, theta 4-8 Hz, alpha
%   8-12 Hz, beta 12-32 Hz and gamma 32-80 Hz.
%
% Syntax:
%   [erp, synch_eeg, trigger_time_sec, time_vec] = trigger_avg_erp(eeg, fs, freq_band, onset_time)
%   [erp, synch_eeg, trigger_time_sec, time_vec, synch_emg] = trigger_avg_erp(eeg, fs, freq_band, onset_time, duration, emg)
%   [...] = trigger_avg_erp(eeg, fs, freq_band, onset_time, duration, emg, baseline_windows)
%   [...] = trigger_avg_erp(eeg, fs, freq_band, onset_time, duration, emg, baseline_windows, remove_mean)
%
% Inputs:
%   eeg: Cell array of the trials, each a vector of the EEG channel of
%       interest (any amplitude unit).
%   fs: Sampling frequency (Hz); need not be an integer.
%   freq_band: EEG band, 'delta', 'theta', 'alpha', 'beta' or 'gamma'.
%   onset_time: Vector of the onset times (s from the start of each trial),
%       one per trial (see trigger_synch; a NaN onset skips its trial).
%   duration (optional): Duration kept after the onset (s). Default: 2.
%   emg (optional): Cell array of the trials of the EMG channel of interest,
%       synchronized like eeg (any amplitude unit). Default: {} (no EMG).
%   baseline_windows (optional): Lengths (s) of the two moving averages that
%       smooth the trial-averaged band power, [first second] (a scalar is
%       used for both). Default: [500 500]/2048 s, i.e. 244 ms each (the 500
%       samples tuned for 2048 Hz BioSemi data). Converted to
%       round(window*fs) samples; each must be positive, finite and cover at
%       least one sample (errors trigger_avg_erp:badWindow and
%       trigger_avg_erp:shortWindow).
%   remove_mean (optional): true to subtract the mean of each synchronized
%       trial before the band-pass filter, so that a DC offset of the
%       recording does not produce a filter transient at the start of the
%       trials; synch_eeg is returned unchanged. Default: false (the trials
%       are filtered as given).
%   Optional inputs not specified must be given as [] (duration and emg, or
%   all of them).
%
% Outputs:
%   erp: Smoothed trial-averaged band power, 1 x N (N synchronized samples;
%       squared units of eeg).
%   synch_eeg: Cell array of the synchronized EEG trials (trigger_synch; units
%       of eeg).
%   trigger_time_sec: Onset time on the synchronized axis (s).
%   time_vec: Time vector (s) of erp, (1:N)/fs from trigger_synch, common to
%       all trials; the onsets sit at time_vec(round(trigger_time_sec*fs)) =
%       trigger_time_sec.
%   synch_emg: Cell array of the synchronized EMG trials (units of emg; when
%       emg is given).
%
% Notes:
%   The band-pass filter and the moving averages extend over the trial
%   ends: keep the analysis window away from the first and last few hundred
%   milliseconds of the synchronized trials. A DC offset that is large
%   relative to the rhythm leaks through the start transient of the
%   band-pass filter and dominates the first part of erp: remove it before
%   (or with remove_mean = true).
%
% Example:
%   % Beta-band ERD/ERS of 20 trials at 512 Hz, 2 s after the onsets
%   [erp, ~, t_on, t] = trigger_avg_erp(eeg, 512, 'beta', onset_time, 2, []);
%   plot(t - t_on, erp); xlabel('time from onset (s)'); ylabel('beta power');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: calls baseline_sliding_window_twice
%      and bp_filter_complex_ma (it had local copies of BaseLine2 and
%      BPFilter5); onset_time may be a vector (one onset per trial);
%      synch_emg holds all the trials; the smoothing windows are an input in
%      seconds; time_vec common to all trials; Python port. Details under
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
%   2026: Included in OSET; baseline_sliding_window_twice instead of the
%       local copy of BaseLine2 and bp_filter_complex_ma instead of the local
%       copy of BPFilter5 (identical for even window lengths, as the
%       defaults at 2048 Hz). Fixed:
%       onset_time may be a vector (one onset per trial, as documented; a
%       vector raised an error); the synch_emg output is the cell array of
%       all trials (was the first trial); a single trial gave a scalar (the
%       mean over trials has an explicit dimension).
%   2026: The smoothing windows are an input in seconds (baseline_windows);
%       the default is the former 500 samples at 2048 Hz (identical results
%       at 2048 Hz; at other rates the windows now cover the same 244 ms).
%       time_vec from trigger_synch is (1:N)/fs, common to all trials (was
%       the sample numbers of the last trial / fs).
%   2026: Option remove_mean (default false, results unchanged): subtracts
%       the mean of each synchronized trial before the band-pass filter.
%   2026 (v5.1.0): The error for an unknown frequency band name has an identifier
%       (trigger_avg_erp:band).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none, duration and emg, or all three ([] for a default)
if nargin < 4
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 4
    duration = 2;
    emg = {};
elseif nargin > 4
    if ~any(size(varargin, 2) == [2 3 4])
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            duration = 2;
        else
            duration = varargin{1};
        end
        if isempty(varargin{2})
            emg = {};
        else
            emg = varargin{2};
        end
    end
end
baseline_windows = [500 500]/2048; % seconds (the samples tuned for 2048 Hz BioSemi data)
if numel(varargin) >= 3 && ~isempty(varargin{3})
    baseline_windows = varargin{3};
end
remove_mean = false;
if numel(varargin) >= 4 && ~isempty(varargin{4})
    remove_mean = logical(varargin{4});
end
if (~(iscell(eeg) && iscell(emg)))
    error('***input EEG/EMG data have to be stored in a cell with each array correspond to one trial***')
end
if (~(isscalar(fs) && isscalar(duration) && isvector(onset_time)))
    error('***specified sampling frequency and duration have to be scalars***')
end
L = window_samples(baseline_windows, fs, 'baseline_windows');
if ~ischar(freq_band)
    error('***specified frequency band have to be a string; avaiable options: <delta> <theta> <alpha> <beta> <gamma>***')
else
    if(~(strcmp(freq_band, 'delta') || strcmp(freq_band, 'theta') || strcmp(freq_band, 'alpha') || strcmp(freq_band, 'beta') || strcmp(freq_band, 'gamma')))
        error('trigger_avg_erp:band', '***typo in your specified frequency band string***')
    end
end

% align the trials on their onsets
if isempty(emg)
    [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec] = trigger_synch(eeg, fs, onset_time, duration, emg);
else
    [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec, synch_emg] = trigger_synch(eeg, fs, onset_time, duration, emg);
    varargout = {synch_emg};
end

% band of the rhythm (center f0 and bandwidth bw, Hz)
if (strcmp(freq_band, 'delta')) % frequency range of interest for "Delta" band: 1-4Hz
    f0 = 2.5; bw = 3;
elseif (strcmp(freq_band, 'theta')) % frequency range of interest for "Theta" band: 4-8Hz
    f0 = 6; bw = 4;
elseif (strcmp(freq_band, 'alpha')) % frequency range of interest for "Alpha" band: 8-12Hz
    f0 = 10; bw = 4;
elseif (strcmp(freq_band, 'beta')) % frequency range of interest for "Beta" band: 12-32Hz
    f0 = 22; bw = 20;
elseif (strcmp(freq_band, 'gamma')) % frequency range of interest for "Gamma" band: 32-80Hz
    f0 = 56; bw = 48;
else
	error('The Name of the EEG Frequency Band Misspelled, Check for Typos..!')
end
% instantaneous band power of every trial, averaged over the trials (keeps the induced activity)
CIC_ord = 5; % order of the band-pass filter
if remove_mean
    ensemble_eeg = ensemble_eeg - mean(ensemble_eeg, 2); % a DC offset would leak through the filter transient
end
bp_filtered_eeg = bp_filter_complex_ma(ensemble_eeg , f0/fs, bw/fs, CIC_ord);
erp_env = mean(bp_filtered_eeg.^2, 1); % over trials (also for a single trial)

% smoothing by two cascaded moving averages
approach = 'mn';
erp = baseline_sliding_window_twice(erp_env, L(1), L(2), approach); % L: baseline_windows in samples

end

function L = window_samples(w, fs, name)
% window_samples - The two smoothing window lengths in samples.
%   w (seconds) is one length for both windows or two lengths; each must be
%   positive and finite (error trigger_avg_erp:badWindow) and cover at least
%   one sample (trigger_avg_erp:shortWindow). Returns the 1 x 2 vector
%   round(w*fs) (name labels the input in the error messages).
if ~(isnumeric(w) && isreal(w) && any(numel(w) == [1 2]) && all(isfinite(w(:))) && all(w(:) > 0))
    error('trigger_avg_erp:badWindow', '%s must be one or two positive finite lengths (seconds)', name);
end
if any(w(:)*fs < 1)
    error('trigger_avg_erp:shortWindow', '%s is shorter than one sample at fs = %g Hz', name, fs);
end
L = round(w(:)'*fs) .* [1 1];
end
