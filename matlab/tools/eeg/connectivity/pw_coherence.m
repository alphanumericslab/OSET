function pwcoher = pw_coherence(eeg, fs, onset_time, varargin)
% pw_coherence - Pairwise magnitude squared coherence (MSC) of EEG channels in 1-s steps around the movement onset.
%
%   Functional connectivity of the motor cortex in a frequency band, as the
%   spectral coherence of every electrode pair [1]. The magnitude squared
%   coherence of two signals x and y,
%
%       C_xy(f) = |S_xy(f)|^2 / (S_xx(f) * S_yy(f)),
%
%   is between 0 (no linear relation at frequency f) and 1 (a constant gain
%   and phase relation). Each trial is band-pass filtered in freq_rng
%   (bp_filter_complex_ma, order 5); the duration of interest around the
%   onset is cut into consecutive 1-s steps, and in each step the MSC of
%   every channel pair is estimated by Welch's method (mscohere: Hamming
%   segments of seg_len seconds with the given overlap), averaged over the
%   frequency bins inside freq_rng, then over the trials. Unlike the PLV
%   (pw_plv), the coherence weights the phase relation by the amplitudes.
%
% Syntax:
%   pwcoher = pw_coherence(eeg, fs, onset_time)
%   pwcoher = pw_coherence(eeg, fs, onset_time, freq_rng, duration, plot_flag)
%   pwcoher = pw_coherence(eeg, fs, onset_time, freq_rng, duration, plot_flag, seg_len, overlap)
%
% Inputs:
%   eeg: Cell array of the trials, each a channels x samples matrix of the
%       EEG channels of interest (the same channels in every trial; any
%       amplitude unit: the result does not depend on it).
%   fs: Sampling frequency (Hz); need not be an integer.
%   onset_time: Movement onset (s from the start of each trial), a scalar:
%       the same onset for all trials (e.g. trials already synchronized).
%   freq_rng (optional): Frequency band of interest [low, high] (Hz).
%       Default: [12, 32] (beta).
%   duration (optional): Time range around the onset [-a, b] (s): the steps
%       are the 1-s intervals of round((-a:b)*fs) samples from the onset.
%       Default: [-3, 2] (five steps).
%   plot_flag (optional): 'plot' (contour maps of the MSC matrices) or
%       'noplot' (a warning reminds that the plots are off). Default: 'plot'.
%   seg_len (optional): Length of the Welch segments (Hamming windows), in
%       seconds: round(seg_len*fs) samples, at least 2 samples and at most
%       1 s (one step). Default: 0.2 s, which gives K = 8 or 9 segments per
%       1-s step with overlap = 0.5 (see the bias in the Notes) and a 2.5-Hz
%       bin spacing (5-Hz resolution), fine enough for bands of a few Hz.
%   overlap (optional): Overlap of consecutive Welch segments, as a fraction
%       of seg_len in [0, 1) (round(overlap*round(seg_len*fs)) samples).
%       Default: 0.5, the usual Welch overlap for a Hamming window (nearly
%       twice as many segments as without overlap, almost independent for
%       white signals).
%   Optional inputs not specified must be given as [] (the first three, or
%   all five).
%
% Outputs:
%   pwcoher: Cell array (1 x steps) of the channels x channels MSC
%       matrices (magnitude-squared coherence, dimensionless, 0 to 1), averaged over the trials; cell k is the step from
%       duration(1) + k - 1 to duration(1) + k seconds after the onset.
%
% Requirements:
%   Signal Processing Toolbox (hamming, mscohere)
%
% Notes:
%   - Sample indexes: the onset is sample round(onset_time*fs) (1-based) and
%     step k covers the samples onset + round((duration(1) + k - 1)*fs) to
%     onset + round((duration(1) + k)*fs), both included (N = about fs + 1
%     samples; consecutive steps share their boundary sample). The steps
%     must lie inside every trial.
%   - mscohere uses a DFT of 2*round(seg_len*fs) points and two-sided bins
%     (0 to fs); the MSC is averaged over the bins f with
%     freq_rng(1) <= f <= freq_rng(2). The error pw_coherence:noBins is
%     raised if no bin falls inside freq_rng (decrease seg_len or widen the
%     band); invalid seg_len or overlap raise pw_coherence:segLen and
%     pw_coherence:overlap.
%   - The MSC of K Welch segments is biased upwards: for independent
%     channels its expected value is about 1/K_eff, where K_eff <= K is the
%     number of effectively independent segments, so values near 1/K_eff
%     mean no coherence. With noverlap = round(overlap*L) samples of a
%     segment of L samples, a step of N samples has
%     K = floor((N - noverlap)/(L - noverlap)) segments; K_eff = K for
%     independent white channels (MSC about 0.11 with the defaults, K = 9 at
%     512 Hz). The band-pass prefilter makes the channels narrowband and
%     correlated over a few tenths of a second, so the overlapping segments
%     are less independent: about 0.2 for independent white EEG in the
%     default band [12, 32] Hz at 512 Hz.
%
% Example:
%   % Beta-band coherence of 3 channels over 10 trials of 6 s at 256 Hz,
%   % movement onset at 3.5 s, steps from -3 to +2 s
%   eeg = arrayfun(@(k) randn(3, 6*256), 1:10, 'UniformOutput', false);
%   pwcoher = pw_coherence(eeg, 256, 3.5, [12 32], [-3 2], 'noplot');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862), where it was
%      named PWCoherence. Migrated into OSET in 2026 with these changes:
%      snake_case name (PWCoherence remains as a deprecated MATLAB wrapper);
%      calls bp_filter_complex_ma (it had a local copy of BPFilter5); onset
%      and steps rounded to samples; Welch segments set by the inputs
%      seg_len and overlap (the fixed 1024-sample window failed below 1024
%      Hz); the MSC is averaged over the bins inside freq_rng (it was over
%      all the bins); more than 9 steps can be plotted; Python port. Details
%      under Revision History.
%
% References:
%   [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal
%       Processing: an ERP and functional connectivity MATLAB toolbox - User
%       Guide, Version 1.0," arXiv:1907.02862, 2019.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET as pw_coherence (formerly PWCoherence; the old
%       name is a deprecated wrapper); bp_filter_complex_ma instead of the
%       local copy of BPFilter5 (identical). The onset and the steps are
%       rounded to samples (a non-integer onset_time*fs or fs failed).
%   2026: Welch segments set by the new inputs seg_len (default 0.2 s) and
%       overlap (default 0.5): about 8-9 segments per 1-s step. The fixed
%       1024-sample window failed below 1024 Hz and gave a single segment
%       (coherence 1) below 2048 Hz; the interim 0.5-s window with a
%       1-sample overlap gave two segments (a bias of about 0.5 for
%       independent channels). The MSC is averaged over the bins inside
%       freq_rng (was over all the bins: about 0.56 for independent white EEG
%       at 512 Hz).
%   2026: More than 9 steps are plotted in a near-square grid (the plot
%       stopped on an undefined variable).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none, the first three, or all five ([] for a default)
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    freq_rng = [12, 32];
    duration = [-3, 2];
    plot_flag = 'plot';
elseif nargin > 3
    if ~any(size(varargin, 2) == [3, 5])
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
            plot_flag = 'plot';
        else
            plot_flag = varargin{3};
        end
    end
end
% Welch segments: defaults, then the trailing inputs when given
seg_len = 0.2; % Welch segment (s): 8-9 segments per 1-s step with 50% overlap
overlap = 0.5; % Welch overlap (fraction of seg_len)
if length(varargin) == 5
    if ~isempty(varargin{4})
        seg_len = varargin{4};
    end
    if ~isempty(varargin{5})
        overlap = varargin{5};
    end
end
if ~(isscalar(seg_len) && isreal(seg_len) && isfinite(seg_len) && round(seg_len*fs) >= 2 && seg_len <= 1)
    error('pw_coherence:segLen', '***seg_len must be a scalar in seconds, of at least 2 samples and at most 1 s (one step)***')
end
if ~(isscalar(overlap) && isreal(overlap) && overlap >= 0 && overlap < 1)
    error('pw_coherence:overlap', '***overlap must be a scalar fraction in [0, 1)***')
end
if (~(isscalar(fs) && isscalar(onset_time)))
    error('***fs and trigger time have to be scalars. Refer to manual for more details***')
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

% Welch parameters and the bins inside the band; band-pass prefilter; 1-s steps
wlen = round(seg_len*fs);                   % Welch segment (samples)
window = hamming(wlen);                     % window for MSC calculation
nfft = 2*wlen;                              % DFT points (bin spacing fs/nfft)
noverlap = round(overlap*wlen);             % number of overlapping samples
in_band = (0:nfft-1)*fs/nfft;               % two-sided bin frequencies of mscohere
in_band = in_band >= freq_rng(1) & in_band <= freq_rng(2); % bins averaged
if ~any(in_band)
    error('pw_coherence:noBins', '***no frequency bin (spacing %g Hz) inside freq_rng: decrease seg_len or widen the band***', fs/nfft);
end
f0 = (freq_rng(2)+freq_rng(1))/2;           % center frequency for filter
bw = freq_rng(2)-freq_rng(1);               % bandwidth of frequency filter
CIC_ord = 5;                                % order of frequency filter
time_steps = round((duration(1):duration(2)).*fs); % step boundaries (samples)

% pairwise MSC of every trial in every step
onset_sampl = round(onset_time*fs); % fs need not be an integer
coher = cell(1, length(eeg));
for i=1:length(eeg)
    % frequency filtering within specified frequency range
    bp_filtered_eeg = bp_filter_complex_ma(eeg{i} , f0/fs, bw/fs, CIC_ord);
    [m, ~] = size(bp_filtered_eeg);

    % Welch MSC of every channel pair in every step (boundary samples included)
    MSC = cell(1, length(time_steps)-1);
    for k=1:length(time_steps)-1
        time_vec = onset_sampl+time_steps(k):onset_sampl+time_steps(k+1);
        Cxy = zeros(m);
        for j=1:m
            for c=1:m
                cxy = mscohere(bp_filtered_eeg(j, time_vec), bp_filtered_eeg(c, time_vec),...
                    window, noverlap, nfft, fs, 'twosided');
                Cxy(j, c) = mean(cxy(in_band)); % over the bins inside freq_rng
            end
        end
        MSC{k} = Cxy;
    end
    coher{i} = MSC;
end

% average over the trials
pwcoher = cell(1, length(time_steps)-1);
for i=1:length(time_steps)-1
    sum_coher = zeros(m);
    for j=1:length(eeg)
        sum_coher = sum_coher + coher{j}{i};
    end
    mean_coher = sum_coher/length(eeg);
    pwcoher{i} = mean_coher;
end

% contour maps of the MSC matrices: up to 9 steps in at most a 3 x 3 grid, more
% steps in a near-square grid
if (strcmp('plot', plot_flag))
    figure
    L = length(pwcoher);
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
    for i=1:length(pwcoher)
        subplot(ind1, ind2, i)
        contourf(pwcoher{i}, 8)
        colormap jet
        xlabel(sprintf('(%d) to (%d) Sec', time_steps(i)/fs, time_steps(i+1)/fs));
        ylabel(sprintf('Pairwise MSC (%d-%dHz)', freq_rng(1), freq_rng(2)))
    end
elseif (strcmp('noplot', plot_flag))
    warning('Result visualization is OFF, change the setting if you wish to visualize the connectivity results!!')
end

end
