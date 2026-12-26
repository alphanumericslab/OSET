function [emg_quant, synch_emg2, ecg_estimate2_bl, time_vec] = emg_quantification(emg_data, fs, emg_onset_sampl, varargin)
% emg_quantification - EMG quantification: ECG removal, onset synchronization and averaged rectified EMG of all trials.
%
%   Quantifies the EMG of an active muscle over repeated trials of a motor
%   task, following the usual steps of EMG quantification (Ricamato and
%   Hidler, 2005):
%     1. ECG removal: the ECG that contaminates the EMG (e.g. trunk or
%        shoulder muscles) is removed with the 1-30 Hz band, where most of
%        the ECG power lies. Each trial is band-pass filtered in 1-30 Hz
%        (elliptic, 2nd-order prototype, i.e. a 4th-order band-pass, 0.1 dB
%        pass-band ripple, 50 dB stop-band attenuation, applied
%        forward-backward for zero phase), then smoothed by two cascaded
%        moving averages (ecg_baseline_windows), and this band-limited
%        component (the ECG estimate) is subtracted from the trial. The
%        subtraction acts as a zero-phase 1-30 Hz band-stop: the EMG content
%        of that band is removed with the ECG (an ECG-free signal loses
%        nearly all of its power below 10 Hz and most of it up to 25 Hz),
%        and the content above about 40 Hz is kept unchanged.
%     2. Synchronization: the trials after the ECG removal are aligned on
%        their movement onsets. With m the earliest onset, each trial keeps the m samples
%        up to its onset and round(duration*fs) samples after it, so the
%        onset of every trial falls on sample m of the synchronized trials.
%     3. Averaging: the synchronized trials are full-wave rectified (abs)
%        and averaged over the trials.
%     4. Envelope: the average is smoothed by two cascaded moving averages
%        (envelope_baseline_windows); the result is the quantified EMG, whose
%        peak (activation strength) and slope after the onset (activation
%        speed) are typical measures.
%
% Syntax:
%   [emg_quant, synch_emg2, ecg_estimate2_bl, time_vec] = emg_quantification(emg_data, fs, emg_onset_sampl)
%   [emg_quant, synch_emg2, ecg_estimate2_bl, time_vec] = emg_quantification(emg_data, fs, emg_onset_sampl, duration)
%   [...] = emg_quantification(emg_data, fs, emg_onset_sampl, duration, ecg_baseline_windows, envelope_baseline_windows)
%
% Inputs:
%   emg_data: cell array (1 x trials) of the EMG of each trial, one channel
%       per trial as a vector (row or column; any amplitude unit), e.g. the
%       emg_data output of emg_trials_from_bdf (ADC units)
%   fs: sampling frequency (Hz); need not be an integer
%   emg_onset_sampl: vector of the movement onset samples (1-based), one
%       per trial, e.g. from emg_trials_from_bdf or emg_onset. A trial with
%       a NaN onset (no onset found by emg_onset) is skipped with a warning
%       (emg_quantification:nanOnset) naming it; if no trial has an onset,
%       the error emg_quantification:noOnset is raised. Every trial with an
%       onset must have at least round(duration*fs) samples after it: a
%       shorter trial raises the error emg_quantification:shortTrial, which
%       names the trial, its length and the samples needed (it is not cut
%       short or padded)
%   duration (optional): duration of the signal kept after the onset
%       (seconds); round(duration*fs) samples are kept (default: 2)
%   ecg_baseline_windows (optional): lengths (seconds) of the two moving
%       averages that smooth the 1-30 Hz ECG estimate, [first second] (a
%       scalar is used for both) (default: [20 40]/2048 s, i.e. 9.8 and
%       19.5 ms, the 20 and 40 samples tuned for 2048 Hz BioSemi data)
%   envelope_baseline_windows (optional): lengths (seconds) of the two
%       moving averages that smooth the averaged rectified EMG, [first
%       second] (a scalar is used for both) (default: [200 200]/2048 s, i.e.
%       97.7 ms each)
%   The windows are converted to round(window*fs) samples; a window must
%   be positive, finite and cover at least one sample (window*fs >= 1;
%   errors emg_quantification:badWindow and emg_quantification:shortWindow)
%
% Outputs:
%   emg_quant: quantified EMG, the smoothed average of the rectified
%       synchronized trials (1 x (m + round(duration*fs)) samples, same units
%       as emg_data)
%   synch_emg2: matrix (trials x samples) of the ECG-free EMG trials
%       synchronized on the movement onset (the trials with an onset, in
%       their order; units of emg_data); the onset is on sample m, the earliest onset
%   ecg_estimate2_bl: cell array of the ECG estimate of each trial, i.e. the
%       smoothed 1-30 Hz component that step 1 subtracts (all trials, also
%       those skipped for a NaN onset; units of emg_data). It holds the ECG
%       and whatever else the trial contains in that band
%   time_vec: time vector (seconds) of emg_quant and synch_emg2, (1:L)/fs
%       for L samples; the onset is at m/fs
%
% Requirements:
%   Signal Processing Toolbox (ellip, filtfilt)
%
% Notes:
%   Optional inputs that are not specified must be given as [] (empty).
%   Every trial is processed as a row vector (the moving averages of
%   baseline_sliding_window_twice run along the second dimension).
%   The original user guide (Mahalingam and Seraj 2019, Sec. 2.2.7)
%   describes the ECG estimate as "LPF+MF" (the 1-30 Hz filter, then a
%   median filter), while the original code, and this function, smooth it
%   with two cascaded moving averages (ecg_baseline_windows).
%
% Example:
%   % Trials read from BioSemi files and their onsets, then 2 s after onset
%   [~, emg_data, fs, emg_onset_sampl] = emg_trials_from_bdf(10, 64, 65, 1, 'trial_%d.bdf');
%   [emg_quant, ~, ~, time_vec] = emg_quantification(emg_data, fs, emg_onset_sampl, 2);
%   plot(time_vec, emg_quant); xlabel('time (s)');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: calls baseline_sliding_window_twice
%      (it had a local copy of BaseLine2); typos that made every call fail
%      fixed; the smoothing windows are inputs in seconds (defaults: the
%      former samples at 2048 Hz); a trial with a NaN onset is skipped; a
%      single trial, non-integer duration*fs and column-vector trials
%      handled; Python port. Details under Revision History.
%
% References:
%   E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing:
%     an ERP and functional connectivity MATLAB toolbox - User Guide,
%     Version 1.0," arXiv:1907.02862, 2019.
%   A. L. Ricamato and J. M. Hidler, "Quantification of the dynamic
%     properties of EMG patterns during gait," Journal of Electromyography
%     and Kinesiology, vol. 15, no. 4, pp. 384-392, 2005, doi:10.1016/j.jelekin.2004.10.003.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET; baseline_sliding_window_twice instead of the
%       local copy of BaseLine2 (identical for the even window lengths used
%       here). Fixed typos that made every call fail (isscaler; duration
%       assigned the varargin cell)
%   2026: Averages over trials with an explicit dimension (a single trial
%       gave a scalar); one onset per trial is required (a single trial, with
%       a scalar onset, was rejected)
%   2026: round(duration*fs) samples after the onset (the colon floored a
%       non-integer duration*fs)
%   2026: A trial with a NaN onset (from emg_onset) is skipped with a
%       warning; an error if none remains (was an index error)
%   2026: Smoothing windows are inputs in seconds (ecg_baseline_windows,
%       envelope_baseline_windows); the defaults are the former 20/40 and
%       200/200 samples at 2048 Hz (identical results at 2048 Hz; at other
%       rates the windows now cover the same durations)
%   2026: Column-vector trials: the ECG estimate was not smoothed (the moving
%       averages ran along a singleton dimension); each trial is now a row
%   2026 (v5.1.0): A trial that ends before its onset + duration raises the
%       error emg_quantification:shortTrial naming the trial (was an index
%       error that did not name it; the Python version cut the trials
%       short). Help: the ECG removal subtracts the 1-30 Hz component, EMG
%       content included (the help said that the low-frequency EMG is kept)
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs and defaults ([] selects a default)
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    duration = 2;
elseif nargin > 3
    if size(varargin, 2) > 3
        error('***wrong number of variable input arguments: <duration>, <ecg_baseline_windows> and <envelope_baseline_windows> may be entered***')
    else
        if isempty(varargin{1})
            duration = 2;
        else
            duration = varargin{1};
        end
    end
end
% Smoothing windows (seconds); the defaults are the sample counts tuned for 2048 Hz BioSemi data
ecg_baseline_windows = [20 40]/2048;
envelope_baseline_windows = [200 200]/2048;
if numel(varargin) >= 2 && ~isempty(varargin{2})
    ecg_baseline_windows = varargin{2};
end
if numel(varargin) >= 3 && ~isempty(varargin{3})
    envelope_baseline_windows = varargin{3};
end
if (~(isscalar(fs) && isscalar(duration)))
    error('***sampling frequency and duration have to be scalars***')
end
L_ecg = window_samples(ecg_baseline_windows, fs, 'ecg_baseline_windows');
L_env = window_samples(envelope_baseline_windows, fs, 'envelope_baseline_windows');
if ~iscell(emg_data)
    error('***input EMG data needs to be stored in a cell array. Refer to the manual for more details***')
end
if (iscell(emg_onset_sampl) || numel(emg_onset_sampl) ~= length(emg_data)) % one onset per trial (a scalar for one trial)
    error('***wrong format for EMG onset samples vector: one onset per trial is needed. Refer to manual for more details***')
end

% ECG estimate: 1-30 Hz zero-phase elliptic band-pass (the main ECG band),
% smoothed by two cascaded moving averages
ellip_lpfilt_order2 = 2;             % prototype order (4th-order band-pass)
lpcutt_off_freq2 = [1 30];           % elliptic band-pass filter cut-off frequencies (Hz)
[lp_numerator_coeff2, lp_denominator_coeff2] = ellip(ellip_lpfilt_order2, 0.1,...
    50, lpcutt_off_freq2/(fs/2), 'bandpass');
% freqz(lp_numerator_coeff2, lp_denominator_coeff2)  % filter visualization
ecg_estimate2 = cell(1, length(emg_data));
ecg_estimate2_bl = cell(1, length(emg_data));
for i=1:length(emg_data)
    ecg_estimate2{i} = filtfilt(lp_numerator_coeff2, lp_denominator_coeff2, emg_data{i}(:).'); % row trial
    ecg_estimate2_bl{i} = baseline_sliding_window_twice(ecg_estimate2{i}, L_ecg(1), L_ecg(2), 'mn');
end

% Trials without an onset (NaN from emg_onset) are skipped
keep = find(~isnan(emg_onset_sampl(:)'));
for i = find(isnan(emg_onset_sampl(:)'))
    warning('emg_quantification:nanOnset', ...
        'Trial %d has no movement onset (NaN): skipped.', i);
end
if isempty(keep)
    error('emg_quantification:noOnset', ...
        '***no trial has a movement onset (all onsets are NaN)***');
end

% ECG removal: subtract the ECG estimate from each trial
trigger_time = min(emg_onset_sampl(keep));
post_move_time = round(duration*fs); % fs need not be an integer; duration required after movement onset in seconds
emg_pure2 = cell(1, length(emg_data));
for i=1:length(emg_data)
    emg_pure2{i} = emg_data{i}(:).' - ecg_estimate2_bl{i};
end

% Synchronization: each trial keeps the trigger_time samples up to its onset and
% post_move_time after it, so all onsets fall on sample trigger_time
for k=1:length(keep)
    i = keep(k);
    % A trial must reach onset + post_move_time samples (an index error would not name the trial)
    if emg_onset_sampl(i) + post_move_time > numel(emg_pure2{i})
        error('emg_quantification:shortTrial', ...
            'EMG trial %d has %d samples: %d are needed (%d samples after its onset at sample %d).', ...
            i, numel(emg_pure2{i}), emg_onset_sampl(i) + post_move_time, post_move_time, emg_onset_sampl(i));
    end
    sampl_vec = emg_onset_sampl(i)-trigger_time+1:emg_onset_sampl(i)+post_move_time;
    synch_emg2(k, :) = emg_pure2{i}(sampl_vec); % variable size. DO NOT preallocate
end
% Quantified EMG: envelope (two cascaded moving averages) of the trial average
% of the full-wave rectified EMG
emg_avg3 = mean(abs(synch_emg2), 1); % over trials (also for a single trial)
time_vec = (1:length(sampl_vec))/fs;
emg_quant = baseline_sliding_window_twice(emg_avg3, L_env(1), L_env(2), 'mn');

end

function L = window_samples(w, fs, name)
% window_samples - Converts one or two window lengths in seconds (a scalar
% is used for both stages) to two lengths of round(w*fs) samples, after
% checking that they are positive, finite and at least one sample long.
if ~(isnumeric(w) && isreal(w) && any(numel(w) == [1 2]) && all(isfinite(w(:))) && all(w(:) > 0))
    error('emg_quantification:badWindow', '%s must be one or two positive finite lengths (seconds)', name);
end
if any(w(:)*fs < 1)
    error('emg_quantification:shortWindow', '%s is shorter than one sample at fs = %g Hz', name, fs);
end
L = round(w(:)'*fs) .* [1 1];
end
