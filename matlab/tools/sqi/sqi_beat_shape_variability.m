function [index, rank] = sqi_beat_shape_variability(x, ff, fs, varargin)
% sqi_beat_shape_variability - Signal quality index from the beat-to-beat consistency of the ECG beat shape.
%
%   The R peaks of each channel are detected (peak_det_local_search, with the
%   rough heart rate ff), the beats are cut around them, and the index measures
%   how well a single beat shape explains all the beats. A clean ECG channel
%   repeats almost the same waveform beat after beat; noise, artifacts and
%   wrong peak detections make the beats differ. Higher values indicate better
%   channels, so the default ranking is 'descend' (best channel first). The
%   method selects the measure:
%     - 'STACKED_BEAT_EIG' (default): the beats (beat_width samples centered on
%       each R peak, event_stacker) are the rows of a matrix B; the index is
%       the share of the leading eigenvalue of B*B' in the sum of its
%       eigenvalues, i.e. the fraction of the stacked-beat energy captured by
%       one beat shape (between 1/number of beats and 1).
%     - 'AVG_BEAT_MAX': the mean and standard deviation of the beats
%       (avg_beat_calculator) are computed; the index is the peak absolute
%       amplitude of the mean beat over the mean beat-to-beat standard
%       deviation (an ensemble signal-to-noise ratio).
%     - 'AVG_BEAT_VAR': as 'AVG_BEAT_MAX' with the standard deviation of the
%       mean beat over its samples in the numerator.
%     - 'AVG_BEAT_MAX_PEAK_ALIGNED', 'AVG_BEAT_VAR_PEAK_ALIGNED': as above on
%       the channel normalized to unit variance, each beat offset by its
%       R-peak value before averaging (avg_beat_calculator 'peak'), so that
%       R-peak amplitude changes do not count as shape variability.
%   beat_width is the full beat width in every method: the
%   avg_beat_calculator methods use the half-window (beat_width - 1)/2 on
%   each side of the R peak, so that with the default (the mean RR interval)
%   every method averages windows of one RR interval centered on the R peak.
%
% Syntax:
%   [index, rank] = sqi_beat_shape_variability(x, ff, fs)
%   [index, rank] = sqi_beat_shape_variability(x, ff, fs, method, num_peak_det_itr, beat_width, ranking_mode, plot_results)
%
% Inputs:
%   x: Multichannel ECG (channels x samples; any amplitude unit: the index does
%       not depend on it); each channel is made zero-mean.
%   ff: Rough heart rate (Hz), e.g. 72/60 = 1.2 for 72 beats per minute.
%   fs: Sampling frequency (Hz).
%   method (optional): 'STACKED_BEAT_EIG' (default), 'AVG_BEAT_MAX',
%       'AVG_BEAT_MAX_PEAK_ALIGNED', 'AVG_BEAT_VAR' or
%       'AVG_BEAT_VAR_PEAK_ALIGNED' (see above).
%   num_peak_det_itr (optional): Iterations of peak_det_local_search.
%       Default: 1.
%   beat_width (optional): Beat width (samples), an odd integer; an even
%       value is increased by one with a warning. Default: the mean RR
%       interval of each channel, made odd.
%   ranking_mode (optional): 'ascend' or 'descend' order of rank.
%       Default: 'descend'.
%   plot_results (optional): Plot each channel with its detected R peaks
%       (one figure per channel). Default: 0.
%
% Outputs:
%   index: Signal quality index of each channel (channels x 1, unitless).
%       NaN for a channel on which the index is undefined: a flat channel
%       (zero energy after mean removal, e.g. all zeros), a channel with a
%       NaN sample, or one on which fewer than two R peaks are found.
%   rank: Channel numbers sorted by index in ranking_mode (channels x 1);
%       the channels with a NaN index are last in either order.
%
% Revision History:
%   2009: First release
%   2023: Added other modes and merged with deprecated versions
%       ChannelIndex9 and ChannelIndex14
%   2026: plot_results is read from its own (8th) argument; it was read from
%       ranking_mode, so any ranking_mode turned plotting on. Replaced the
%       deprecated EventStacker with event_stacker (same computation).
%   2026: AVG_BEAT_* methods: beat_width is the full beat width, as in
%       STACKED_BEAT_EIG (half-window (beat_width - 1)/2; it was passed as the
%       half-window, so each averaged beat spanned two RR intervals)
%   2026 (v5.1.0): A flat channel (e.g. all zeros), a channel with a NaN
%       sample or with fewer than two detected R peaks gets a NaN index and
%       is ranked last in either ranking mode (the call errored)
%   2026 (v5.1.0): The errors for an undefined method have an identifier
%       (sqi_beat_shape_variability:method).
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1})
    method = varargin{1};
else
    method = 'STACKED_BEAT_EIG';
end

if nargin > 4 && ~isempty(varargin{2})
    num_peak_det_itr = varargin{2};
else
    num_peak_det_itr = 1;
end

if nargin > 5 && ~isempty(varargin{3})
    beat_width = varargin{3};
    if mod(beat_width, 2) == 0 % beat_width must be odd
        beat_width = beat_width + 1;
        warning('beat_width must be an odd integer. updated to the next odd number.')
    end
    beat_width_auto = false;
else
    beat_width_auto = true;
end

% Check for sorting mode argument
if nargin > 6 && ~isempty(varargin{4})
    ranking_mode = varargin{4};
    if ~isequal(ranking_mode, 'ascend') && ~isequal(ranking_mode, 'descend')
        error('Undefined ranking mode. Please use ''ascend'' or ''descend''.');
    end
else
    ranking_mode = 'descend';
end

if nargin > 7 && ~isempty(varargin{5})
    plot_results = varargin{5};
else
    plot_results = 0;
end

if ~any(strcmp(method, {'STACKED_BEAT_EIG', 'AVG_BEAT_MAX', 'AVG_BEAT_MAX_PEAK_ALIGNED', 'AVG_BEAT_VAR', 'AVG_BEAT_VAR_PEAK_ALIGNED'}))
    error('sqi_beat_shape_variability:method', 'Undefined method');
end

L1 = size(x,1);
L2 = size(x,2);

% Remove the channel means, so that the beat shapes are measured about zero
index = zeros(L1,1);
mn = mean(x,2)*ones(1,L2);
x = x - mn;

for i = 1 : L1
    % A flat channel (no energy about its mean) or a NaN sample: no beat shape to measure
    if ~(sum(x(i,:).^2) > 0)
        index(i) = NaN;
        continue
    end
    % R peaks of this channel; the beat width follows its own mean RR interval unless given
    [peaks, peak_indexes] = peak_det_local_search(x(i,:), ff/fs, [], num_peak_det_itr);
    % Fewer than two R peaks: no RR interval and no beat-to-beat variability
    if numel(peak_indexes) < 2
        index(i) = NaN;
        continue
    end
    if beat_width_auto
        beat_width = round(mean(diff(peak_indexes)));
        if mod(beat_width, 2) == 0 % beat_width must be odd
            beat_width = beat_width + 1;
        end
    end
    switch method
        case 'STACKED_BEAT_EIG'
            % Share of the stacked-beat energy in the leading eigenvector (one common beat shape)
            stacked_beats = event_stacker(x(i, :), peak_indexes, beat_width);
            [~, D] = eig(stacked_beats*stacked_beats');
            eigs_sorted = sort(diag(D), 'descend');
            index(i) = eigs_sorted(1)/sum(eigs_sorted);
        case 'AVG_BEAT_MAX' % ChannelIndex9
            % Peak of the mean beat over the mean beat-to-beat standard deviation
            x_normalized = x(i,:) - mean(x(i,:));
            [beat_avg, beat_std] = avg_beat_calculator(x_normalized, peaks, (beat_width - 1)/2, 'none');
            index(i) = max(abs(beat_avg)) / mean(beat_std);
        case 'AVG_BEAT_MAX_PEAK_ALIGNED' % ChannelIndex14
            % Unit-variance channel, beats offset by their R-peak value before averaging
            x_normalized = (x(i,:) - mean(x(i,:))) / std(x(i,:));
            [beat_avg, beat_std] = avg_beat_calculator(x_normalized, peaks, (beat_width - 1)/2, 'peak');
            index(i) = max(abs(beat_avg)) / mean(beat_std);
        case 'AVG_BEAT_VAR'
            % Spread of the mean beat over the mean beat-to-beat standard deviation
            x_normalized = x(i,:) - mean(x(i,:));
            [beat_avg, beat_std] = avg_beat_calculator(x_normalized, peaks, (beat_width - 1)/2, 'none');
            index(i) = std(beat_avg) / mean(beat_std);
        case 'AVG_BEAT_VAR_PEAK_ALIGNED'
            % As AVG_BEAT_VAR on the unit-variance channel, beats offset by their R-peak value
            x_normalized = (x(i,:) - mean(x(i,:))) / std(x(i,:));
            [beat_avg, beat_std] = avg_beat_calculator(x_normalized, peaks, (beat_width - 1)/2, 'peak');
            index(i) = std(beat_avg) / mean(beat_std);
        otherwise
            error('sqi_beat_shape_variability:method', 'Undefined method');
    end

    if plot_results
        tt = (0:length(x(i, :))-1)/fs;
        figure
        plot(tt, x(i,:));
        hold on
        plot(tt(peak_indexes), x(i, peak_indexes), 'ro', 'markersize', 14);
        grid
        xlabel('time(s)');
        ylabel('Amplitude');
        title(['channel #', num2str(i)]);
    end
end

% Rank the channels by their index (an undefined, NaN, index is ranked last in either order)
[~, rank] = sort(index, ranking_mode, 'MissingPlacement', 'last');
