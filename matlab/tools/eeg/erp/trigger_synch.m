function [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec, varargout] = trigger_synch(eeg, fs, onset_time, varargin)
% trigger_synch - Synchronizes EEG (and EMG) trials on their movement onsets.
%
%   Event-related analyses average repeated trials aligned on the event.
%   With onsets at different times in the trials, each trial is cut so that
%   its onset falls on the same sample: with m the earliest onset (in
%   samples), every trial keeps the m samples up to and including its onset
%   and round(duration*fs) samples after it. The aligned trials share one
%   time axis, on which every onset is at m/fs (trigger_time_sec). The EMG
%   trials, when given, are cut identically. Typical use: the input stage of
%   trigger_avg_erp and trigger_avg_tf_erp [1].
%
% Syntax:
%   [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec] = trigger_synch(eeg, fs, onset_time)
%   [ensemble_eeg, synch_eeg, trigger_time_sec, time_vec, synch_emg] = trigger_synch(eeg, fs, onset_time, duration, emg)
%
% Inputs:
%   eeg: Cell array of the trials, each a vector of the EEG channel of
%       interest (any amplitude unit; e.g. from emg_trials_from_bdf, ADC units).
%   fs: Sampling frequency (Hz); need not be an integer.
%   onset_time: Vector of the onset times (s from the start of each trial),
%       one per trial; the onset of trial i is sample round(onset_time(i)*fs)
%       (1-based). A trial with a NaN onset (no onset found by emg_onset) is
%       skipped with a warning (trigger_synch:nanOnset) naming it; if no
%       trial has an onset, the error trigger_synch:noOnset is raised. An
%       EEG or EMG trial with an onset that has fewer than
%       round(onset_time(i)*fs) + round(duration*fs) samples raises the
%       error trigger_synch:shortTrial, which names the trial, its length
%       and the samples needed.
%   duration (optional): Duration kept after the onset (s); round(duration*fs)
%       samples. Default: 2.
%   emg (optional): Cell array of the trials of the EMG channel of interest,
%       cut like eeg (any amplitude unit). Default: {} (no EMG).
%   Optional inputs not specified must be given as [] (both or none).
%
% Outputs:
%   ensemble_eeg: Synchronized EEG trials, trials x (m + round(duration*fs))
%       (rows in the order of synch_eeg; units of eeg).
%   synch_eeg: Cell array of the synchronized EEG trials (units of eeg; the
%       trials with an onset, in their order; also for ensemble_eeg and
%       synch_emg).
%   trigger_time_sec: Onset time on the synchronized axis (s), m/fs, with m
%       the earliest onset (samples).
%   time_vec: Time vector (s) common to all trials, (1:m+post)/fs with
%       post = round(duration*fs); sample m of every synchronized trial is
%       that trial's onset, so the onsets sit at time_vec(m) =
%       trigger_time_sec.
%   synch_emg: Cell array of the synchronized EMG trials (units of emg; when
%       emg is given).
%
% Notes:
%   Every trial must contain round(duration*fs) samples after its onset; a
%   shorter trial is an error (it is not cut short or padded).
%
% Example:
%   % Three trials at 500 Hz with onsets at 1, 1.2 and 1.1 s, 2 s kept after each
%   eeg = {randn(1, 2000), randn(1, 2000), randn(1, 2000)};
%   [ens, ~, t_on, t] = trigger_synch(eeg, 500, [1 1.2 1.1], 2, []);
%   plot(t, mean(ens, 1)); xline(t_on); xlabel('time (s)');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: onset_time may be a vector (one
%      onset per trial); each row of ensemble_eeg is its own trial (all rows
%      were the last trial); synch_emg holds all the trials; onsets and
%      duration rounded to samples; a trial with a NaN onset is skipped;
%      time_vec common to all trials; Python port. Details under Revision
%      History.
%
% References:
%   [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal
%       Processing: an ERP and functional connectivity MATLAB toolbox - User
%       Guide, Version 1.0," arXiv:1907.02862, 2019.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET. Fixed: onset_time may be a vector (one onset per
%       trial, as documented; a vector raised an error); each row of
%       ensemble_eeg is its own trial (all rows were the last trial); the
%       synch_emg output is the cell array of all trials (was the first
%       trial); the onsets and the duration are rounded to samples (a
%       non-integer onset_time*fs failed).
%   2026: A trial with a NaN onset (from emg_onset) is skipped with a
%       warning; an error if none remains (was an index error).
%   2026: time_vec is (1:m+post)/fs, common to all trials, with the onsets
%       at trigger_time_sec (was the sample numbers of the last trial / fs:
%       it depended on the trial order and was offset from
%       trigger_time_sec).
%   2026 (v5.1.0): A trial that ends before its onset + duration raises the
%       error trigger_synch:shortTrial naming the trial (was an index error
%       that did not name it; the Python version cut the trial short).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none or both ([] for a default)
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    duration = 2;
    emg = {};
elseif nargin > 3
    if size(varargin, 2) ~= 2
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
if (~(iscell(eeg) && iscell(emg)))
    error('***input EEG/EMG data have to be stored in a cell with each array correspond to one trial***')
end
if (~(isscalar(fs) && isscalar(duration) && isvector(onset_time)))
    error('***specified sampling frequency and duration have to be scalars***')
end

% onset samples; the trials without an onset (NaN from emg_onset) are skipped
onset_sampl = round(onset_time*fs); % fs need not be an integer
no_onset = find(isnan(onset_sampl(:)'));
for i = no_onset
    warning('trigger_synch:nanOnset', ...
        'Trial %d has no movement onset (NaN): skipped.', i);
end
keep = setdiff(1:length(eeg), no_onset);
if isempty(keep)
    error('trigger_synch:noOnset', ...
        '***no trial has a movement onset (all onsets are NaN)***');
end
% each trial keeps the trigger_time samples up to its onset and post_move_time samples after it,
% so that every onset falls on sample trigger_time (the earliest onset)
synch_eeg = cell(1, length(keep));
trigger_time = min(onset_sampl(~isnan(onset_sampl)));
trigger_time_sec = trigger_time/fs;
post_move_time = round(duration*fs); % fs need not be an integer
for k=1:length(keep)
    i = keep(k);
    check_trial_length('EEG', i, numel(eeg{i}), onset_sampl(i), post_move_time);
    sampl_vec = onset_sampl(i)-trigger_time+1:onset_sampl(i)+post_move_time;
    synch_eeg{k} = eeg{i}(sampl_vec);
end
time_vec = (1:trigger_time+post_move_time)/fs; % onsets at time_vec(trigger_time) = trigger_time_sec
ensemble_eeg = zeros(length(synch_eeg), length(sampl_vec));
for j=1:length(synch_eeg)
    ensemble_eeg(j, :) = synch_eeg{j};
end

% the EMG trials are cut like the EEG trials
if ~isempty(emg)
    keep_emg = setdiff(1:length(emg), no_onset);
    synch_emg = cell(1, length(keep_emg));
    for k=1:length(keep_emg)
        i = keep_emg(k);
        check_trial_length('EMG', i, numel(emg{i}), onset_sampl(i), post_move_time);
        sampl_vec = onset_sampl(i)-trigger_time+1:onset_sampl(i)+post_move_time;
        synch_emg{k} = emg{i}(sampl_vec);
    end
    varargout = {synch_emg};
end

end

function check_trial_length(kind, i, n, onset, post)
% A trial must reach onset + post samples (an index error would not name the trial)
if onset + post > n
    error('trigger_synch:shortTrial', ...
        '%s trial %d has %d samples: %d are needed (%d samples after its onset at sample %d).', ...
        kind, i, n, onset + post, post, onset);
end
end
