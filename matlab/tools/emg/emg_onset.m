function [onset_sampl, onset_time] = emg_onset(emg, fs, W, varargin)
% emg_onset - EMG (movement) onset detection by thresholding the trend of the windowed standard deviation.
%
%   Detects the movement onset of one EMG trial (e.g. a surface EMG of an
%   active muscle during a cued or self-paced motor task) with a simple
%   two-stage thresholding scheme, a variant of the double-threshold
%   framework of Bonato et al. (1998) and Drapala et al. (2012):
%     1. Event detection: the standard deviation (STD) of the EMG is
%        computed in consecutive windows of W + 1 samples, with a step of W
%        samples (adjacent windows share one sample). The STD follows the
%        local EMG amplitude, which rises sharply when the muscle activates.
%     2. Trend: the STD sequence is smoothed by two cascaded centered moving
%        averages of 51 windows each (baseline_sliding_window_twice with
%        L1 = L2 = 50, 'mn'), which suppresses isolated spikes, e.g. QRS
%        complexes of the ECG picked up by the EMG electrodes.
%     3. Onset: the first window whose smoothed STD reaches th_coeff times
%        the STD of the whole trial. The onset sample is W times the index of
%        that window (the last-but-one sample of the window).
%   The threshold is relative to the whole trial, which contains both rest
%   and activity; th_coeff (and W) are empirical and should be tuned to the
%   recording and the task. The trend spans about 100 windows (two
%   cascaded 51-window averages), so the detected onset may precede or
%   follow the true onset, depending on th_coeff relative to the rest and
%   active STD levels.
%   The function also prints the detected onset in the Command Window.
%
% Syntax:
%   [onset_sampl, onset_time] = emg_onset(emg, fs, W)
%   [onset_sampl, onset_time] = emg_onset(emg, fs, W, Trl, th_coeff)
%
% Inputs:
%   emg: EMG of one trial, one channel (vector, 1 x N or N x 1; any amplitude
%       unit: the threshold is relative to its STD), preferably
%       with its baseline drift removed (see emg_trials_from_bdf). A matrix
%       (several channels) raises the error emg_onset:channels: call
%       emg_onset once per channel. The trial must be longer than W samples
%   fs: sampling frequency (Hz); need not be an integer
%   W: window step of the STD (samples, positive integer); each window has
%       W + 1 samples (e.g. 30 samples, 15 ms, at 2048 Hz)
%   Trl (optional): trial number, only used in the printed and warning
%       messages (default: 1)
%   th_coeff (optional): threshold coefficient, a multiple of the STD of
%       the whole trial (default: 1)
%
% Outputs:
%   onset_sampl: sample number (1-based) of the movement onset; NaN, with
%       the warning emg_onset:noOnset, if the smoothed STD never reaches the
%       threshold or the trial is constant (zero variance: no transition,
%       e.g. an all-zero or a flat nonzero record)
%   onset_time: onset time in seconds, onset_sampl/fs (NaN if no onset)
%
% Notes:
%   Optional inputs that are not specified must be given as [] (empty):
%   both Trl and th_coeff must be passed when any one of them is.
%
% Example:
%   % Simulated 6 s trial at 2048 Hz: rest noise, then muscle activity from 3.5 s
%   fs = 2048; t = (0:6*fs-1)/fs;
%   emg = 0.05*randn(size(t)) + (t >= 3.5).*randn(size(t));
%   [onset_sampl, onset_time] = emg_onset(emg, fs, 30, 1, []);
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: calls baseline_sliding_window_twice
%      (it had a local copy of BaseLine2); NaN outputs and a warning when no
%      onset is found (the empty outputs made emg_trials_from_bdf fail);
%      several channels raise an error (they were mixed into one sequence);
%      Python port. Details under Revision History.
%
% References:
%   E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing:
%     an ERP and functional connectivity MATLAB toolbox - User Guide,
%     Version 1.0," arXiv:1907.02862, 2019.
%   P. Bonato, T. D'Alessio, and M. Knaflitz, "A statistical method for the
%     measurement of muscle activation intervals from surface myoelectric
%     signal during gait," IEEE Transactions on Biomedical Engineering,
%     vol. 45, no. 3, pp. 287-299, 1998, doi:10.1109/10.661154.
%   J. Drapala, K. Brzostowski, A. Szpala, and A. Rutkowska-Kucharska, "Two
%     stage EMG onset detection method," Archives of Control Sciences,
%     vol. 22, no. 4, pp. 427-440, 2012, doi:10.2478/v10170-011-0033-z.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET; baseline_sliding_window_twice instead of the
%       local copy of BaseLine2 (identical for the even window lengths used
%       here); the help lists the optional arguments in the order the code
%       reads them (Trl, th_coeff)
%   2026: NaN outputs and a warning when no onset is found (the empty
%       outputs made emg_trials_from_bdf fail)
%   2026: Several channels raise an error (emg_onset:channels); they were
%       mixed column-major into one sequence
%   2026-12-24: A constant (zero-variance) trial returns the no-onset
%       result (NaN, with the warning emg_onset:noOnset); the zero
%       threshold was reached by the zero STD trend at the first window
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs and defaults: the optional arguments come as a pair (Trl, th_coeff), [] for a default
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    Trl = 1;
    th_coeff = 1;
elseif nargin > 3
    if size(varargin, 2) ~= 2
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            Trl = 1;
        else
            if isscalar(varargin{1})
                Trl = varargin{1};
            else
                error('***current trial number has to be a scalar***')
            end
        end
        if isempty(varargin{2})
            th_coeff = 1;
        else
            if isscalar(varargin{2})
                th_coeff = varargin{2};
            else
                error('*** threshold coefficient has to be a scalar***')
            end
        end
    end
end
% One channel only: a matrix would be read column-major as one sequence
if isscalar(emg)
    error('***input EMG has to be a double vector or matrix***')
end
if ~isvector(emg)
    error('emg_onset:channels', ...
        '***input EMG has to be one channel (a vector); call emg_onset once per channel***')
end
if (~(isscalar(fs) && isscalar(W)))
    error('*** sampling frequency and window length have to scalars***')
end

% A constant trial (zero variance) has no transition: no onset (its zero
% STD trend would reach the zero threshold at once)
if all(emg(:) == emg(1))
    warning('emg_onset:noOnset', 'No movement onset found for trial %d: the EMG is constant (zero variance).', Trl);
    onset_sampl = NaN;
    onset_time = NaN;
    return
end

% Event detection: STD of consecutive windows of W + 1 samples, step W
for i=1:W:length(emg)-W
    emg_std(((i-1)/W)+1) = std(emg(i:i+W)); % variable size; do not preallocate
end

% Trend of the STD: two cascaded 51-window moving averages damp isolated
% peaks (e.g. ECG QRS complexes) and keep the sustained rise of muscle activity
LL = [50, 50];
emg_std_trend = baseline_sliding_window_twice(emg_std, LL(1), LL(2), 'mn');

% Onset: first window whose STD trend reaches th_coeff times the STD of the
% whole trial (rest and activity together)
th = th_coeff*std(emg);
onset_win = find(emg_std_trend>=th, 1);
if isempty(onset_win)
    warning('emg_onset:noOnset', ['No movement onset found for trial %d: the smoothed EMG standard ' ...
        'deviation never reaches %g times that of the whole EMG.'], Trl, th_coeff);
    onset_sampl = NaN;
    onset_time = NaN;
    return
end
onset_sampl = W*onset_win; % sample index of the window (its last-but-one sample)
onset_time = (onset_sampl)/fs;
disp('*******************************************************************************************************')
fprintf('**  Detected Movement Onset for Trial %d is on sample (%d), corresponding to time (%.2f) seconds  **\n', Trl, onset_sampl, onset_time)
disp('*******************************************************************************************************')

end
