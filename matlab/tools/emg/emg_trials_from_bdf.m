function [eeg_data, emg_data, fs, varargout] = emg_trials_from_bdf(trl_num, elec_num, emg_ch, eeg_ch, filename, varargin)
% emg_trials_from_bdf - Reads EEG/EMG trials from BioSemi BDF files, removes the baseline drift and detects the EMG (movement) onsets.
%
%   Reads one BioSemi BDF file per trial of a motor-task session (EEG and
%   EMG recorded together) and conditions the trials for ERP and EMG
%   analysis:
%     1. Reading: eeg_read_bdf reads all channels; the EEG channels of
%        interest are taken among the first elec_num channels (the EEG
%        electrodes) and the EMG channel(s) among all channels of the file.
%     2. Drift removal: the baseline drift is estimated by two cascaded
%        centered moving averages of round(700*fs/2048) and
%        round(500*fs/2048) samples (0.34 and 0.24 s; baseline_sliding_window_twice,
%        'mn') and subtracted, from the EMG and, with drift_flag = 'drift',
%        from the EEG.
%     3. Onset detection (onset_flag = 1): emg_onset on the drift-free EMG
%        channel of interest, with a standard-deviation window step of
%        round(30*fs/2048) samples (15 ms, at least 2), the default
%        threshold coefficient (1) and the trial number in its messages.
%   The window lengths were tuned for 2048 Hz BioSemi recordings and are
%   scaled to the sampling frequency of each file.
%
% Syntax:
%   [eeg_data, emg_data, fs] = emg_trials_from_bdf(trl_num, elec_num, emg_ch, eeg_ch, filename)
%   [eeg_data, emg_data, fs, emg_onset_sampl, emg_onset_time] = emg_trials_from_bdf(trl_num, elec_num, emg_ch, eeg_ch, filename, drift_flag, onset_flag)
%
% Inputs:
%   trl_num: number of trials (files 1..trl_num)
%   elec_num: number of EEG electrodes, the first elec_num channels of the
%       files
%   emg_ch: EMG channel of interest (scalar, 1-based, among all channels of
%       the file). A vector of channels is accepted: emg_data then holds all
%       of them (channels x samples) and the movement onset is detected on
%       the first one, emg_ch(1) (emg_onset takes one channel)
%   eeg_ch: EEG channel(s) of interest (scalar or vector, 1-based, among the
%       EEG electrodes)
%   filename: file name format with one integer field for the trial
%       number, e.g. 'trial_%d.bdf' (sprintf)
%   drift_flag (optional): 'drift' removes the drift of the EMG and EEG;
%       'nodrift' removes it from the EMG only (default: 'drift')
%   onset_flag (optional): 1 detects the movement onset of every trial, 0
%       skips it (default: 1)
%
% Outputs:
%   eeg_data: cell array (1 x trials) of the EEG channels of interest of
%       each trial (channels x samples), drift-free with 'drift'; in ADC units
%       (the raw BDF digital values of eeg_read_bdf: no gain is applied)
%   emg_data: cell array (1 x trials) of the drift-free EMG channel(s) of
%       interest of each trial (channels x samples); in ADC units, as eeg_data
%   fs: sampling frequency (Hz) of the files (that of the last file read)
%   emg_onset_sampl: 1 x trials vector of the movement onset samples
%       (1-based; NaN for a trial without onset); only with onset_flag = 1
%   emg_onset_time: 1 x trials vector of the onset times in seconds (NaN
%       if none); only with onset_flag = 1
%
% Requirements:
%   BDF reader (third_party) (via eeg_read_bdf): MATLAB package oset_eeg_read_bdf (G. Tcheslavski),
%     not a MathWorks toolbox, kept in third_party/eeg-read-bdf under its author's terms and added
%     to the path by setup_oset (see matlab/README.md)
%
% Notes:
%   Optional inputs that are not specified must be given as [] (empty):
%   both drift_flag and onset_flag must be passed when any one of them is.
%   Each trial must be longer than the onset window (see emg_onset).
%
% Example:
%   % 10 trials, 64 EEG electrodes, EMG on channel 65, EEG channel C3 = 13
%   [eeg_data, emg_data, fs, onset_sampl, onset_time] = ...
%       emg_trials_from_bdf(10, 64, 65, 13, 'subject1_trial_%d.bdf');
%   emg_quant = emg_quantification(emg_data, fs, onset_sampl);
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862), where it was
%      named bdf2mat_main. Migrated into OSET in 2026 with these changes:
%      renamed from bdf2mat_main (it remains as a deprecated MATLAB
%      wrapper); the call to emg_onset fixed (every call with onset_flag = 1
%      failed); the windows scaled by fs/2048 (tuned for 2048 Hz); a trial
%      without an onset gets NaN; the onset is detected once with 'nodrift',
%      on the first channel of a vector emg_ch; Python port. Details under
%      Revision History.
%
% References:
%   E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing:
%     an ERP and functional connectivity MATLAB toolbox - User Guide,
%     Version 1.0," arXiv:1907.02862, 2019.
%
% Revision History:
%   2018: First release as bdf2mat_main (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET. Fixed: the onset detection passed the trial
%       number alone to emg_onset, which requires both optional arguments,
%       so every call with onset_flag = 1 failed
%   2026: Renamed from bdf2mat_main (purpose-based names); bdf2mat_main
%       remains as a deprecated wrapper
%   2026: Windows scaled by fs/2048 (the drift baselines of 700 and 500
%       samples and the onset window of 30 samples were tuned for 2048 Hz
%       BioSemi recordings; identical results at 2048 Hz); a trial without an
%       onset gets NaN (with a warning) instead of an error
%   2026: With drift_flag = 'nodrift' the onset is detected once (it was
%       detected twice with the same result, the first time reported as
%       trial 1)
%   2026: With a vector emg_ch the onset is detected on the first channel,
%       emg_ch(1) (the channels were mixed column-major into one sequence;
%       emg_onset now rejects several channels)
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs and defaults: the optional arguments come as a pair, [] for a default
if nargin < 5
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 5
    drift_flag = 'drift';
    onset_flag = 1;
elseif nargin > 5
    if size(varargin, 2) ~= 2
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            drift_flag = 'drift';
        else
            drift_flag = varargin{1};
        end
        if isempty(varargin{2})
            onset_flag = 1;
        else
            onset_flag = varargin{2};
        end
    end
end
if (~(isscalar(trl_num) && isscalar(elec_num) && isscalar(onset_flag)))
    error('***trial and electrode numbers have to be a scalar***')
end
if (~(isa(emg_ch, 'double') && isa(eeg_ch, 'double')))
    error('***EMG and EEG channels of interest have to be a doubles (i.e. integer or vector of indices)***')
end
if (~(ischar(filename) && ischar(drift_flag)))
    error('***filename and drift_flag have to be strings***')
else
    if (~(strcmp(drift_flag, 'drift') || strcmp(drift_flag, 'nodrift')))
		error('***typo in your specified drift_flag string***')
    end
end

% Read and condition the trials, one file per trial
emg_data = cell(1, trl_num);
eeg_data = cell(1, trl_num);
emg_onset_sampl = zeros(1, trl_num);
emg_onset_time = zeros(1, trl_num);
approach = 'mn';
for i=1:trl_num
    % Read the file and separate the EEG and EMG channels of interest
    [data, ~, ~, ~, fs, ~, ~, ~] = eeg_read_bdf(sprintf(filename, i), 'all', 'n');
    % Windows tuned for 2048 Hz BioSemi recordings, scaled to fs
    L = max(1, round([700, 500] * fs / 2048)); % drift baseline windows (0.34 and 0.24 s)
    window = max(2, round(30 * fs / 2048));     % onset STD window (15 ms)
    eeg_all = data(1:elec_num ,:);
    if (isscalar(eeg_ch) || isscalar(emg_ch))
        emg = data(emg_ch, :);
        eeg = eeg_all(eeg_ch, :);
    elseif (isa(eeg_ch, 'double') || isa(emg_ch, 'double'))
        [~, nn] = size(data);
        emg = zeros(length(emg_ch), nn);
        eeg = zeros(length(eeg_ch), nn);
        for lll=1:length(emg_ch)
            emg(lll, :) = data(emg_ch(lll), :);
        end
        for ll=1:length(eeg_ch)
            eeg(ll, :) = eeg_all(eeg_ch(ll), :);
        end
    end
    % The EEG keeps its recording reference (no re-referencing)

    if (strcmp(drift_flag, 'drift'))
        % Drift removal: subtract the two-stage moving-average baseline
        emg = emg - baseline_sliding_window_twice(emg, L(1), L(2), approach);
        eeg = eeg - baseline_sliding_window_twice(eeg, L(1), L(2), approach);
    elseif (strcmp(drift_flag, 'nodrift'))
        % EEG kept as recorded; the EMG drift is still removed for onset detection
        emg = emg - baseline_sliding_window_twice(emg, L(1), L(2), approach);
    else
        error('You need to choose an option to deal with DRIFT')
    end

    % EMG onset, on the channel of interest (the first one if emg_ch is a vector)
    if onset_flag == 1
        [emg_onset_sampl(i), emg_onset_time(i)] = emg_onset(emg(1, :), fs, window, i, []);
    end

    % Store the conditioned trial
    emg_data{i} = emg;
    eeg_data{i} = eeg;
    eeg = [];
end
if onset_flag == 1
    varargout{1} = emg_onset_sampl;
    varargout{2} = emg_onset_time;
end

end
