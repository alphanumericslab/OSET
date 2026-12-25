function tcplv = tc_plv(eeg, fs, onset_time, varargin)
% tc_plv - Time course of the phase locking value (PLV) between EEG channels in 1-s steps around the movement onset.
%
%   Follows the phase synchrony of one electrode pair, or of a reference
%   electrode with every electrode, before and after a movement [1, 2]. For
%   each trial, the instantaneous phase of the channels in freq_rng is
%   estimated by the transfer function perturbation method (phase_est: a
%   Monte Carlo average over pertnum randomly perturbed band-pass filters,
%   robust to the phase jumps of low-envelope segments [3]). The duration of
%   interest around the onset is cut into consecutive 1-s steps; in each
%   step the PLV (plv_phase_seq: the modulus of the mean phasor of the phase
%   difference) is computed, then averaged over the trials:
%   - pairofint = 'all': the PLV of the reference channel refchan with every
%     channel, a channels x steps map (row refchan is 1);
%   - pairofint = [a, b]: the PLV time course of channels a and b.
%   pw_plv gives the full channels x channels matrix of every step.
%
% Syntax:
%   tcplv = tc_plv(eeg, fs, onset_time)
%   tcplv = tc_plv(eeg, fs, onset_time, freq_rng, duration, pairofint, pertnum)
%   tcplv = tc_plv(eeg, fs, onset_time, freq_rng, duration, pairofint, pertnum, refchan)
%
% Inputs:
%   eeg: Cell array of the trials, each a channels x samples matrix of the
%       EEG channels of interest (the same channels in every trial; any
%       amplitude unit: the result does not depend on it).
%   fs: Sampling frequency (Hz); need not be an integer.
%   onset_time: Movement onset (s from the start of each trial), a scalar:
%       the same onset for all trials (e.g. trials already synchronized).
%   freq_rng (optional): Frequency band of interest [low, high] (Hz); the
%       phase is estimated with center (low + high)/2 and bandwidth
%       high - low. Default: [12, 32] (beta).
%   duration (optional): Time range around the onset [-a, b] (s): the steps
%       are the 1-s intervals of round((-a:b)*fs) samples from the onset.
%       Default: [-3, 2] (five steps).
%   pairofint (optional): 'all', or the channel pair of interest [a, b]
%       (1-based channel numbers). Default: 'all'.
%   pertnum (optional): Number of perturbations of phase_est. Default: 100.
%   refchan (optional): Reference channel of pairofint = 'all', an integer
%       between 1 and the number of channels (error tc_plv:refchan
%       otherwise). Default: 6 (C3 in the montage of the original toolbox,
%       which needs at least 6 channels). Not used with a channel pair.
%   Optional inputs not specified must be given as [] (the first four, or
%   all five).
%
% Outputs:
%   tcplv: PLV (dimensionless, 0 to 1) averaged over the trials: channels x steps ('all') or
%       1 x steps (a channel pair); column k is the step from
%       duration(1) + k - 1 to duration(1) + k seconds after the onset.
%
% Requirements:
%   Signal Processing Toolbox (via phase_est)
%
% Notes:
%   - Sample indexes: the onset is sample round(onset_time*fs) (1-based) and
%     step k covers the samples onset + round((duration(1) + k - 1)*fs) to
%     onset + round((duration(1) + k)*fs), both included (consecutive steps
%     share their boundary sample). The steps must lie inside every trial.
%   - Each PLV is estimated from about fs + 1 samples, so it is biased
%     upwards for unrelated phases (see pw_plv).
%   - phase_est draws random perturbations (randn, rand); seed with rng for
%     reproducible results.
%
% Example:
%   % Beta-band PLV time course of channels 1 and 2 over 10 trials of 6 s
%   % at 256 Hz, movement onset at 3.5 s, steps from -3 to +2 s
%   eeg = arrayfun(@(k) randn(3, 6*256), 1:10, 'UniformOutput', false);
%   tcplv = tc_plv(eeg, 256, 3.5, [12 32], [-3 2], [1 2], 20);
%   plot(-2.5:1:1.5, tcplv, 'o-'); xlabel('time from onset (s)'); ylabel('PLV');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862), where it was
%      named TCPLV. Migrated into OSET in 2026 with these changes:
%      snake_case name (TCPLV remains as a deprecated MATLAB wrapper); no
%      parallel pool (the random draws of phase_est are reproducible); a
%      numeric channel pair and a single trial handled; onset and steps
%      rounded to samples; refchan input (the reference channel was
%      hard-coded as channel 6, still the default); Python port. Details
%      under Revision History.
%
% References:
%   [1] J. P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela,
%       "Measuring phase synchrony in brain signals," Human Brain Mapping,
%       vol. 8, no. 4, pp. 194-208, 1999,
%       doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C.
%   [2] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal
%       Processing: an ERP and functional connectivity MATLAB toolbox - User
%       Guide, Version 1.0," arXiv:1907.02862, 2019.
%   [3] R. Sameni and E. Seraj, "A robust statistical framework for
%       instantaneous electroencephalogram phase and frequency estimation
%       and analysis," Physiological Measurement, vol. 38, no. 12,
%       pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET as tc_plv (formerly TCPLV; the old name is a
%       deprecated wrapper); calls plv_phase_seq (formerly PLV_PhaseSeq). No
%       parallel pool is started (parfor loops are plain loops, so the
%       random draws of phase_est are reproducible). Fixed: a numeric channel
%       pair failed (isdouble does not exist); a single trial gave a scalar
%       (the mean over trials has an explicit dimension). The onset and the
%       steps are rounded to samples (a non-integer onset_time*fs or fs
%       failed).
%   2026: refchan input: the reference channel of pairofint = 'all' (was
%       hard-coded as channel 6, still the default).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none, the first four, or all five ([] for a default)
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    freq_rng = [12, 32];
    duration = [-3, 2];
    pairofint = 'all';
    pertnum = 100;
    refchan = 6;
elseif nargin > 3
    if size(varargin, 2) ~= 4 && size(varargin, 2) ~= 5
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            freq_rng = [12, 32];
        else
            freq_rng = varargin{1};
        end
        if isempty(varargin{2})
            duration = [-3, 2];
        else
            duration = varargin{2};
        end
        if isempty(varargin{3})
            pairofint = 'all';
        else
            pairofint = varargin{3};
        end
        if isempty(varargin{4})
            pertnum = 100;
        else
            pertnum = varargin{4};
        end
        if size(varargin, 2) < 5 || isempty(varargin{5})
            refchan = 6; % C3 in the original montage
        else
            refchan = varargin{5};
        end
    end
end
if ~(isnumeric(refchan) && isscalar(refchan) && isreal(refchan) && refchan == round(refchan) && refchan >= 1)
    error('tc_plv:refchan', 'refchan must be an integer between 1 and the number of channels');
end
if (~(isscalar(fs) && isscalar(onset_time) && isscalar(pertnum)))
    error('***fs, trigger time and number of perturbations have to be scalars***')
end
if(isscalar(freq_rng) || isscalar(duration))
    error('***frequency range and duration of interest have to be double vectors in form of [a, b]. Refer to manual for details***')
end
if ~iscell(eeg)
    error('***input EEG signal has to be stored in a cell array. Refer to manual for details***')
end
if (~(isa(pairofint, 'double') || ischar(pairofint)))
    error('***wrong format for pariofint variable***')
else
    if isscalar(pairofint)
        error('***wrong format for pariofint variable***')
    end
end

% band of the phase estimation and 1-s steps (samples relative to the onset)
f0 = (freq_rng(2)+freq_rng(1))/2;             % center frequency for filter
bw = freq_rng(2)-freq_rng(1);                 % frequency bandwidth
time_steps = round((duration(1):duration(2)).*fs);   % time steps for PLV measures (1 s)

% PLV of every trial in every step (boundary samples included), then the average over trials
onset_sampl = round(onset_time*fs); % fs need not be an integer
if ischar(pairofint) % in case you want a colored map of tcplv between refchan and every other electrode
    plv_gen = cell(length(eeg));

    for i=1:length(eeg)
        % instantaneous phase of every channel by the TFP method, over the whole trial
        sig_eeg = eeg{i};
        if refchan > size(sig_eeg, 1)
            error('tc_plv:refchan', 'refchan must be an integer between 1 and the number of channels (%d)', size(sig_eeg, 1));
        end
        phase_eeg = zeros(size(sig_eeg));
        for ii=1:size(sig_eeg, 1)
            [phase_eeg(ii, :), ~, ~, ~] = phase_est(sig_eeg(ii, :), fs, f0, bw, pertnum);
        end

        plv = zeros(size(phase_eeg, 1), length(time_steps)-1);
        for j=1:size(phase_eeg, 1)
            % PLV of the reference channel with channel j in every step
            for k=1:length(time_steps)-1
                time_vec = onset_sampl+time_steps(k):onset_sampl+time_steps(k+1);
                plv(j, k) = plv_phase_seq(phase_eeg(refchan, time_vec), phase_eeg(j, time_vec));
            end
        end
        plv_gen{i} = plv;
    end

    % averaging PLV measures across trials
    plv_sum = zeros(size(plv_gen{1}));
    for ll=1:length(plv_gen)
        plv_sum = plv_sum + plv_gen{ll};
    end
    tcplv = plv_sum/length(plv_gen);

elseif isnumeric(pairofint) % in case you only want a single curve between two electrodes

    plv_gen = zeros(length(eeg), length(time_steps)-1);
    for i=1:length(eeg)
        bp_eeg = [eeg{i}(pairofint(1), :); eeg{i}(pairofint(2), :)];
        phase_eeg = zeros(size(bp_eeg));
        % instantaneous phase of the two channels by the TFP method, over the whole trial
        for ii=1:size(bp_eeg, 1)
            [phase_eeg(ii, :), ~, ~, ~] = phase_est(bp_eeg(ii, :), fs, f0, bw, pertnum);
        end

        % PLV of the pair in every step
        plv = zeros(1, length(time_steps)-1);
        for k=1:length(time_steps)-1
            time_vec = onset_sampl+time_steps(k):onset_sampl+time_steps(k+1);
            plv(k) = plv_phase_seq(phase_eeg(1, time_vec), phase_eeg(2, time_vec));
        end
        plv_gen(i, :) = plv;
    end

    % averaging PLV measures across trials
    tcplv = mean(plv_gen, 1); % over trials (also for a single trial)

else
    error('***The entered pair-of-interest format is not correct***')
end

end
