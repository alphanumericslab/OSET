function pwplv = pw_plv(eeg, fs, onset_time, varargin)
% pw_plv - Pairwise phase locking value (PLV) of EEG channels in 1-s steps around the movement onset.
%
%   Functional connectivity of the motor cortex in a frequency band, as the
%   phase synchrony of every electrode pair [1, 2]. For each trial, the
%   instantaneous phase of every channel in freq_rng is estimated by the
%   transfer function perturbation method (phase_est: a Monte Carlo average
%   over pertnum randomly perturbed band-pass filters, robust to the phase
%   jumps of low-envelope segments [3]). The duration of interest around the
%   onset is cut into consecutive 1-s steps; in each step, the PLV of every
%   channel pair (plv_phase_seq: the modulus of the mean phasor of the
%   phase difference) is computed, then averaged over the trials. The
%   result shows how the phase coupling of the electrodes evolves before
%   and after the movement.
%
% Syntax:
%   pwplv = pw_plv(eeg, fs, onset_time)
%   pwplv = pw_plv(eeg, fs, onset_time, freq_rng, duration, pertnum, plot_flag)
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
%   pertnum (optional): Number of perturbations of phase_est. Default: 100.
%   plot_flag (optional): 'plot' (contour maps of the PLV matrices) or
%       'noplot' (a warning reminds that the plots are off). Default: 'plot'.
%   Optional inputs not specified must be given as [] (all four or none).
%
% Outputs:
%   pwplv: Cell array (1 x steps) of the channels x channels PLV matrices
%       (dimensionless, 0 to 1),
%       averaged over the trials; cell k is the step from duration(1) + k - 1
%       to duration(1) + k seconds after the onset.
%
% Requirements:
%   Signal Processing Toolbox (via phase_est)
%
% Notes:
%   - Sample indexes: the onset is sample round(onset_time*fs) (1-based) and
%     step k covers the samples onset + round((duration(1) + k - 1)*fs) to
%     onset + round((duration(1) + k)*fs), both included (consecutive steps
%     share their boundary sample). The steps must lie inside every trial.
%   - Each PLV is estimated from about fs + 1 samples; for independent
%     phases it is biased upwards by about sqrt(pi/(4*fs)), and much more
%     for narrowband phases (the phase changes slowly, so the samples are
%     not independent).
%   - The phase is estimated over the whole trial; keep the steps away from
%     the trial ends, where the band-pass filter transients distort it.
%   - phase_est draws random perturbations (randn, rand); seed with rng for
%     reproducible results.
%
% Example:
%   % Beta-band connectivity of 3 channels over 10 trials of 6 s at 256 Hz,
%   % movement onset at 3.5 s, steps from -3 to +2 s
%   eeg = arrayfun(@(k) randn(3, 6*256), 1:10, 'UniformOutput', false);
%   pwplv = pw_plv(eeg, 256, 3.5, [12 32], [-3 2], 20, 'noplot');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862), where it was
%      named PWPLV. Migrated into OSET in 2026 with these changes:
%      snake_case name (PWPLV remains as a deprecated MATLAB wrapper); no
%      parallel pool (the random draws of phase_est are reproducible); onset
%      and steps rounded to samples; more than 9 steps can be plotted;
%      Python port. Details under Revision History.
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
%   2026: Included in OSET as pw_plv (formerly PWPLV; the old name is a
%       deprecated wrapper); calls plv_phase_seq (formerly PLV_PhaseSeq). No
%       parallel pool is started (parfor loops are plain loops, so the
%       random draws of phase_est are reproducible). The onset and the steps
%       are rounded to samples (a non-integer onset_time*fs or fs failed).
%   2026: More than 9 steps are plotted in a near-square grid (the plot
%       stopped on an undefined variable).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none or all four ([] for a default)
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    freq_rng = [12, 32];
    duration = [-3, 2];
    pertnum = 100;
    plot_flag = 'plot';
elseif nargin > 3
    if size(varargin, 2) ~= 4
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
            pertnum = 100;
        else
            pertnum = varargin{3};
        end
        if isempty(varargin{4})
            plot_flag = 'plot';
        else
            plot_flag = varargin{4};
        end
    end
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
if ischar(plot_flag)
    if (~(strcmp(plot_flag, 'plot') || strcmp(plot_flag, 'noplot')))
		error('***typo in your specified plot_flag string***')
    end
else
    error('***plot_flag has to be a string***')
end

% band of the phase estimation and 1-s steps (samples relative to the onset)
f0 = (freq_rng(2)+freq_rng(1))/2;             % center frequency for filter
bw = freq_rng(2)-freq_rng(1);                         % frequency bandwidth
time_steps = round((duration(1):duration(2)).*fs);   % step boundaries (samples)

% pairwise PLV of every trial in every step
onset_sampl = round(onset_time*fs); % fs need not be an integer
plv_gen = cell(1, length(eeg));
for i=1:length(eeg)
    bp_eeg = eeg{i};
    [m, ~] = size(bp_eeg);
    phase_eeg = zeros(size(bp_eeg));

    % instantaneous phase of every channel by the TFP method, over the whole trial
    for ii=1:m
        [phase_eeg(ii, :), ~, ~, ~] = phase_est(bp_eeg(ii, :), fs, f0, bw, pertnum);
    end

    % PLV of every channel pair in every step (boundary samples included)
    PLV_all = cell(1, length(time_steps)-1);
    for k=1:length(time_steps)-1
        time_vec = onset_sampl+time_steps(k):onset_sampl+time_steps(k+1);
        plv = zeros(m);
        for j=1:m
            for c=1:m
                plv(j, c) = plv_phase_seq(phase_eeg(j, time_vec), phase_eeg(c, time_vec));
            end
        end
        PLV_all{k} = plv;
    end
    plv_gen{i} = PLV_all;
end

% averaging PLV measures across trials
pwplv = cell(1, length(time_steps)-1);
for i=1:length(time_steps)-1
    sum_plv = zeros(m);
    for j=1:length(eeg)
        sum_plv = sum_plv + plv_gen{j}{i};
    end
    mean_plv = sum_plv/length(eeg);
    pwplv{i} = mean_plv;
end

% contour maps of the PLV matrices: up to 9 steps in at most a 3 x 3 grid, more
% steps in a near-square grid
if (strcmp('plot', plot_flag))
    figure
    L = length(pwplv);
    switch L
        case {1, 2, 3}
            ind1 = 1;
            ind2 = L;
        case {4}
            ind1 = 2;
            ind2 = 2;
        case {5, 6}
            ind1 = 2;
            ind2 = 3;
        case {7, 8, 9}
            ind1 = 3;
            ind2 = 3;
        otherwise % more than 9 steps: a near-square grid
            ind2 = ceil(sqrt(L));
            ind1 = ceil(L/ind2);
    end
    for i=1:length(pwplv)
        subplot(ind1, ind2, i)
        contourf(pwplv{i}, 8)
        colormap jet
        xlabel(sprintf('(%d) to (%d) Sec', time_steps(i)/fs, time_steps(i+1)/fs));
        ylabel(sprintf('Pairwise PLV (%d-%dHz)', freq_rng(1), freq_rng(2)))
    end
elseif (strcmp('noplot', plot_flag))
    warning('Result visualization is OFF, change the setting if you wish to visualize the connectivity results!!')
end

end
