function [score1, score2, peaks1, peaks2, rank1, rank2] = sqi_multi_matched_filter(x,f,fs, varargin)
% sqi_multi_matched_filter - Signal quality index based on the output envelope of three fixed-template matched filters and the beat-to-beat variability of that envelope.
%
%   Each channel is passed through three matched filters (correlations with
%   time-reversed templates), each normalized by the square root of the
%   template energy times the channel energy, so that the outputs are
%   normalized cross-correlations. The templates model the QRS complex: a
%   Gaussian, its first derivative and a Gaussian with two negative side
%   lobes (template types 0 and 1), or a Gaussian of given width and its
%   first two derivatives (type 2). Their combined envelope
%   r = sqrt(r1^2 + r2^2 + r3^2) responds to QRS complexes of any polarity
%   and of mono- or biphasic shape. Each output is aligned as in
%   peak_det_matched_filter: with w = round(L/2) for a template of L
%   samples, r(n) is the correlation with template sample L - w + 1 placed
%   at sample n, i.e. the center sample w of an odd template (r peaks at the
%   center of a QRS that matches it) and sample w + 1 = L/2 + 1, the later of
%   the two middle samples, of an even template (the first-difference
%   template of types 0 and 1, whose center lies half a sample earlier).
%   The local peaks of r are detected at the
%   expected heart rate f (peak_det_local_search), and two scores rate each
%   channel:
%     score1: median of r in the pulses of LL samples around the detected
%       peaks over the median of r elsewhere (LL: the longest template), a
%       spike-to-background ratio;
%     score2: the blocks of r of 2 LL samples around the peaks (the first
%       and last beats and the beats closer than LL samples to the record
%       ends excluded) are scaled by std(r), and score2 is one over the mean
%       across samples of their standard deviation across beats: high when
%       the envelope repeats from beat to beat.
%   Channels are ranked by decreasing score, and the R-peak trains of the
%   best channel by each score are returned. A channel without energy (all
%   zeros) or containing a NaN sample has no defined score: it gets NaN for
%   both scores, no peaks, and is ranked last. The method was developed for
%   channel selection in noninvasive fetal ECG recordings (Biglari and
%   Sameni 2016).
%
% Syntax:
%   [score1, score2, peaks1, peaks2, rank1, rank2] = sqi_multi_matched_filter(x, f, fs)
%   [score1, score2, peaks1, peaks2, rank1, rank2] = sqi_multi_matched_filter(x, f, fs, num_peak_det_itr, template_type, template_params, plot_templates)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   f: Rough estimate of the heart rate (Hz), e.g. 72/60 = 1.2 for 72 bpm.
%   fs: Sampling frequency (Hz).
%   num_peak_det_itr (optional): Number of iterations of the peak detector.
%       Default: 1
%   template_type (optional): Template set. Default: 0
%       0: fetal ECG, over t = -0.02 ... 0.02 s (t in s):
%          exp(-t^2/0.007^2), its first difference, and exp(-t^2/0.005^2)
%          with two side lobes -0.2 exp(-(t -/+ 0.007)^2/0.005^2);
%       1: adult ECG, the fetal templates widened about 1.4 times, over
%          t = -0.03 ... 0.03 s: exp(-t^2/0.01^2), its first difference, and
%          exp(-t^2/0.007^2) with side lobes -0.2 exp(-(t -/+ 0.01)^2/0.007^2);
%       2: exp(-t^2/QRS_std^2) over t = -QRS_width/2 ... QRS_width/2 and its
%          first two differences, set by template_params.
%   template_params (optional, template_type 2 only): [QRS_width, QRS_std]
%       (s), the total length of the template and the width parameter of the
%       Gaussian. Default: [0.06, 0.01]
%   plot_templates (optional): Plot the templates (0 or 1). Default: 0
%
% Outputs:
%   score1: Spike-to-background ratio of each channel (1 x channels;
%       dimensionless).
%   score2: Inverse beat-to-beat variability of the envelope of each channel
%       (1 x channels; dimensionless: the matched filter outputs are normalized
%       by the template and signal energies); NaN when no beat block is left, Inf with one block.
%       Both scores are NaN for a channel of zero energy (e.g. all zeros)
%       or with a NaN sample.
%   peaks1: R-peak impulse train (1 x samples) of the best channel by score1;
%       empty (1 x 0) when every channel has a NaN score.
%   peaks2: R-peak impulse train (1 x samples) of the best channel by score2;
%       empty (1 x 0) when every channel has a NaN score.
%   rank1: Channel numbers sorted by decreasing score1 (channels with a NaN
%       score last).
%   rank2: Channel numbers sorted by decreasing score2 (channels with a NaN
%       score last).
%
% References:
%   H. Biglari, R. Sameni, Fetal motion estimation from noninvasive cardiac
%   signal recordings, Physiological Measurement 2016;37(11):2003-2023,
%   doi:10.1088/0967-3334/37/11/2003
%
% Revision History:
%   2015: First release
%   2023: Renamed from deprecated version ChannelIndex12
%   2026: Adult templates (template_type 1; the fetal templates widened about
%       1.4 times, by the maintainer); the Gaussian templates of
%       template_params are template_type 2 (they were type 1, and type 2
%       errored with undefined templates); unknown types error explicitly.
%   2026: Beats whose score-2 block leaves the record are skipped (they
%       errored), and fewer than three peaks give score2 = NaN.
%   2026: Matched-filter alignment w = round(L/2), as in
%       peak_det_matched_filter (it was floor(L/2)): for odd templates the
%       outputs, the envelope and the R-peaks were one sample late; even
%       templates are unchanged (aligned on sample L/2 + 1).
%   2026 (v5.1.0): A channel of zero energy or with a NaN sample gets NaN
%       scores and is ranked last, as every channel with a NaN score (the
%       call errored in filter; in Python the dead channel was ranked best
%       and its peaks returned); peaks1/peaks2 are empty when no channel
%       has a score.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Handle optional arguments
if nargin > 3 && ~isempty(varargin{1})
    num_peak_det_itr = varargin{1};
else
    num_peak_det_itr = 1;
end

if nargin > 4 && ~isempty(varargin{2})
    template_type = varargin{2};
else
    template_type = 0;
end

if nargin > 5 && template_type~= 0 && ~isempty(varargin{3})
    param = varargin{3};
    beat_onset = -param(1)/2; % s
    beat_offset = param(1)/2; % s
    beat_std = param(2); % s
else
    beat_onset = -0.03; % s
    beat_offset = 0.03; % s
    beat_std = 0.01; % s
end

if nargin > 6 && ~isempty(varargin{4})
    plot_templates = varargin{4};
else
    plot_templates = 0;
end

% Templates of the QRS complex; t2 and t3 are the time axes of the
% differenced templates (shifted by half a sample per difference), used for
% plotting only
switch template_type
    case 0 % fetal ECG: narrow templates
        t1 = -.02 : 1/fs : .02; %s
        template1 = exp(-t1.^2/(0.007)^2);
        
        t2 = t1(2 : end) - 1/(2*fs); %s
        template2 = diff(exp(-t1.^2/(0.007)^2));
        
        t3 = t1; %s
        template3 = -.2*exp(-(t1+.007).^2/(0.005)^2) + exp(-t1.^2/(0.005)^2) + -.2*exp(-(t1-.007).^2/(0.005)^2);
    case 1 % adult ECG: the fetal templates widened about 1.4 times
        t1 = -.03 : 1/fs : .03; %s
        template1 = exp(-t1.^2/(0.01)^2);
        
        t2 = t1(2 : end) - 1/(2*fs); %s
        template2 = diff(exp(-t1.^2/(0.01)^2));
        
        t3 = t1; %s
        template3 = -.2*exp(-(t1+.01).^2/(0.007)^2) + exp(-t1.^2/(0.007)^2) + -.2*exp(-(t1-.01).^2/(0.007)^2);
    case 2 % Gaussian of the given width and its first two differences
        t1 = beat_onset : 1/fs : beat_offset;
        template1 = exp(-t1 .^ 2 / beat_std ^ 2);
        
        t2 = t1(2:end) - 1/(2*fs);
        template2 = diff(template1);
        
        t3 = t1(3:end) - 1/(fs);
        template3 = diff(template1, 2);
    otherwise
        error('sqi_multi_matched_filter:template_type', 'Unknown template_type %g (0, 1 or 2).', template_type);
end

% Plot templates if plot_templates flag is set
if plot_templates
    figure;
    plot(t1,template1);
    hold on
    plot(t2,template2);
    plot(t3,template3);
    grid;
    legend('template #1', 'template #2', 'template #3')
    title('R-peak detection matched filter templates')
end

L = size(x,1);
N = size(x,2);

score1 = zeros(1,L);
score2 = zeros(1,L);
ppeaks = zeros(L, N);
for i = 1:L
    xx = x(i,:); % select channel

    % A dead channel (zero energy) or a NaN sample: the normalization is 0/0, no score
    if ~(sum(xx.^2) > 0)
        score1(i) = NaN;
        score2(i) = NaN;
        continue
    end

    % Matched filters: correlation with each template (filter by the
    % time-reversed template), normalized by sqrt(template energy x channel
    % energy), then advanced by w - 1 samples, w = round(L/2), and cropped to
    % the record length, so that r(n) is aligned on template sample L - w + 1
    % (the center of an odd template; as peak_det_matched_filter)
    % First template matched filter
    L1 = length(template1);
    h1 = template1(end:-1:1);
    w1 = round(L1/2);
    r1 = filter(h1,sqrt(sum(h1.^2)*sum(xx.^2)),[xx zeros(1,w1-1)]);
    r1 = r1(w1:N+w1-1);

    % Second template matched filter
    L2 = length(template2);
    h2 = template2(end:-1:1);
    w2 = round(L2/2);
    r2 = filter(h2,sqrt(sum(h2.^2)*sum(xx.^2)),[xx zeros(1,w2-1)]);
    r2 = r2(w2:N+w2-1);

    % Third template matched filter
    L3 = length(template3);
    h3 = template3(end:-1:1);
    w3 = round(L3/2);
    r3 = filter(h3,sqrt(sum(h3.^2)*sum(xx.^2)),[xx zeros(1,w3-1)]);
    r3 = r3(w3:N+w3-1);

    % Envelope of the three outputs: responds to QRS complexes of either
    % polarity and of mono- or biphasic shape
    r = sqrt(r1.^2 + r2.^2 + r3.^2);

    % Find the local peaks of the power envelope
    ppeaks(i, :) = peak_det_local_search(r, f/fs, 1, num_peak_det_itr);

    % Combine all nearby peaks to form a pulse corresponding to the R-peak of length LL (widest template width)
    LL = max([L1 L2 L3]);
    peakpulses = conv(ppeaks(i, :), ones(1, LL), 'same');
    I_spikes = peakpulses == 1;
    I_nonspikes = peakpulses == 0;

    % First score: median envelope in the R-peak pulses over the median elsewhere
    score1(i) = median(r(I_spikes))/median(r(I_nonspikes));

    % Second score: blocks of the envelope of 2*LL samples around the R-peaks,
    % scaled by std(r); one over the mean (across samples) of their standard
    % deviation across beats, high when the envelope repeats from beat to beat
    I = find(ppeaks(i, :) == 1);
    I = I(2 : end - 1); % Exclude first and last beats to avoid boundary effects
    I = I(I - LL >= 1 & I + LL - 1 <= N); % and the beats closer than LL samples to the borders (score NaN if none is left)
    blocks = zeros(length(I), 2*LL);
    for k = 1 : length(I)
        blocks(k, :) = r(I(k) - LL : I(k) + LL - 1)/std(r);
    end
    sample_std = std(blocks, [], 1);
    score2(i) = 1/mean(sample_std);
end

% Rank the channels by decreasing score and return the R-peaks of the best channel by each
% (channels with a NaN score last; no peaks when no channel has a score)
[~, rank1] = sort(score1, 'descend', 'MissingPlacement', 'last');
if ~isnan(score1(rank1(1)))
    peaks1 = ppeaks(rank1(1), :);
else
    peaks1 = zeros(1, 0);
end

[~, rank2] = sort(score2, 'descend', 'MissingPlacement', 'last');
if ~isnan(score2(rank2(1)))
    peaks2 = ppeaks(rank2(1), :);
else
    peaks2 = zeros(1, 0);
end
