function [stacked_events, num_non_zeros] = event_stacker(signal, event_indexes, event_bounds, varargin)
% event_stacker - Synchronous event stacking from a signal and event indexes.
%
%   Cuts a fixed-length window of the signal around each event (R-peak,
%   stimulus time) and stacks the windows as the rows of a matrix, aligned
%   on the event sample. The stacked matrix is the usual input of ensemble
%   methods: averaging (robust_weighted_average), beat-to-beat variability
%   and signal quality indexes, template subtraction (event_canceller) and
%   per-event SNR (event_snr).
%
%   With a scalar width the window is symmetric (half the width on either
%   side of the event); with [left_wing_len, right_wing_len] it is
%   asymmetric, which suits waveforms that extend further on one side of
%   the fiducial point (for the ECG, the T-wave after the R-peak). The
%   parts of a window that fall outside the signal (events near the record
%   ends) are left at zero, and num_non_zeros gives the number of signal
%   samples actually stacked for each event.
%
% Syntax:
%   [stacked_events, num_non_zeros] = event_stacker(signal, event_indexes, event_bounds)
%   [stacked_events, num_non_zeros] = event_stacker(signal, event_indexes, event_bounds, method)
%
% Inputs:
%   signal: Input signal, vector (row or column). Any amplitude unit.
%   event_indexes: Vector of event sample indexes (1-based, within
%       1..length(signal)).
%   event_bounds: Window around each event, in samples:
%       - scalar: event width (odd); an even width is increased by one
%           (with a warning), giving (event_bounds - 1)/2 samples on either
%           side of the event;
%       - two-element vector [left_wing_len, right_wing_len]: the number of
%           samples before and after the event (asymmetric events); the
%           width is left_wing_len + right_wing_len + 1.
%   method (optional): Stacking method; only 'unnormalized' (default) is
%       available.
%
% Outputs:
%   stacked_events: N x W matrix, N = length(event_indexes) and W the
%       window width; row k holds the window of event k, with the event at
%       column (W + 1)/2 (scalar mode) or left_wing_len + 1 (asymmetric
%       mode), and zeros where the window exceeds the signal. Units of signal.
%   num_non_zeros: 1 x N number of signal samples stacked for each event
%       (W except for the events near the signal ends); W - num_non_zeros
%       is the number of zero-padded samples.
%
% Example:
%   % ECG beats from 250 ms before to 450 ms after each R-peak:
%   beats = event_stacker(ecg, r_peaks, round([0.25, 0.45]*fs));
%
% Revision History:
%   2020: First release (EventStacker)
%   2023: Debugged and renamed from the deprecated EventStacker; asymmetric
%       mode added
%   2026: An event whose window lies outside the signal gives a zero row
%       and num_non_zeros 0 (it was negative)
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check if the input signal is a vector
if ~isvector(signal)
    error('First input should be a vector');
end

% Determine the stacking method (default: 'unnormalized')
if nargin < 4
    method = 'unnormalized';
else
    method = varargin{1};
end

signal_len = length(signal); % Signal length
num_events = length(event_indexes); % The number of events
num_non_zeros = zeros(1, num_events);
% Separate the events using the specified method
switch method
    case 'unnormalized'
        if isscalar(event_bounds)
            % Ensure event_bounds is odd
            if mod(event_bounds, 2) == 0
                event_bounds = event_bounds + 1;
                warning('event_bounds must be odd valued (in scalar mode); automatically modified to the closest greater odd value.');
            end

            half_len = floor(event_bounds/2); % Half the window length
            center_index = half_len + 1; % The center index with equal half_len samples on either side
            stacked_events = zeros(num_events, event_bounds); % The matrix for stacking the events
            for mm = 1 : num_events
                % The start of the event separation window (adjusted if exceeds input vector boundary)
                start = event_indexes(mm) - half_len;
                if start < 1
                    start = 1;
                end
                left_wing_len = event_indexes(mm) - start;

                % The stop of the event separation window (adjusted if exceeds input vector boundary)
                stop = event_indexes(mm) + half_len;
                if stop > signal_len
                    stop = signal_len;
                end
                right_wing_len = stop - event_indexes(mm);

                % Separate the event
                stacked_events(mm, center_index - left_wing_len : center_index + right_wing_len) = signal(start : stop);
                num_non_zeros(mm) = max(stop - start + 1, 0); % 0 for a window outside the signal
            end
        elseif isvector(event_bounds) && length(event_bounds) == 2
            left_wing_len0 = event_bounds(1);
            right_wing_len0 = event_bounds(2);
            intermediate_index = left_wing_len0 + 1; % The event (peak) index
            stacked_events = zeros(num_events, left_wing_len0 + right_wing_len0 + 1); % The matrix for stacking the events
            for mm = 1 : num_events
                left_wing_len = left_wing_len0;
                right_wing_len = right_wing_len0;
                % The start of the event separation window (adjusted if exceeds input vector boundary)
                start = event_indexes(mm) - left_wing_len;
                if start < 1
                    start = 1;
                end
                left_wing_len = event_indexes(mm) - start;

                % The stop of the event separation window (adjusted if exceeds input vector boundary)
                stop = event_indexes(mm) + right_wing_len;
                if stop > signal_len
                    stop = signal_len;
                end
                right_wing_len = stop - event_indexes(mm);

                % Separate the event
                stacked_events(mm, intermediate_index - left_wing_len : intermediate_index + right_wing_len) = signal(start : stop);
                num_non_zeros(mm) = max(stop - start + 1, 0); % 0 for a window outside the signal
            end
        else
            error('event_bounds can be either a scalar or a two-element vector; see function help for details.')
        end

        % Under-development: for stretching beats (simplified dynamic time-warping)
        % case 'normalized'
        %     end_of_beat_indexes = round(event_indexes(1:end-1) + event_indexes(2:end)) / 2;
        %     for mm = 1 : length(end_of_beat_indexes)
        %         if mm > 1
        %             start = end_of_beat_indexes(mm-1) + 1;
        %         else
        %             start = 1;
        %         end
        %         stop = end_of_beat_indexes(mm);
        %         left_wing_len = event_indexes(mm) - start;
        %         right_wing_len = stop - event_indexes(mm);
        %
        %         seg_len = left_wing_len + right_wing_len + 1;
        %         % Separate the event
        %         segment = zeros(1, seg_len); % The matrix for stacking the events
        %         segment(center_index - half_len : center_index + half_len) = signal(start : stop);
        %         sagment_resampled = resample(segment, event_bounds, seg_len);
        %         stacked_events(mm, :) = sagment_resampled;
        %         num_non_zeros(mm) = stop - start + 1;
        %     end
    otherwise
        error('Undefined method');
end
