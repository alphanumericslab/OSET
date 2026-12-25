function signal_cancelled = event_canceller(signal, event, event_indexes)
% event_canceller - Synchronous event cancellation: subtracts an event template at given event indexes.
%
%   Removes a recurring waveform of known shape from a signal by
%   subtracting the same template at every occurrence. The template (for
%   example an average ECG beat from robust_weighted_average, or an
%   event-related potential) is aligned on its middle sample with each
%   event index (R-peaks, stimulus times) and subtracted sample by sample:
%
%       signal_cancelled(n) = signal(n) - sum_k event(n - event_indexes(k) + c)
%
%   where the sum runs over the events k within half the template length
%   of sample n, and c is the middle sample of the template. Typical uses
%   are maternal ECG cancellation by template subtraction before fetal ECG
%   extraction, and the removal of stimulus artifacts.
%
%   The subtractions are cumulative (each one is applied to the running
%   output): where two events overlap (indexes closer than the template
%   length, e.g. a long beat template at a high heart rate), both templates
%   are subtracted from the overlapping samples, so that a signal made of
%   the template repeated at the event indexes is cancelled exactly. Events
%   near the signal boundaries are subtracted partially (the template is
%   cropped to the signal).
%
% Syntax:
%   signal_cancelled = event_canceller(signal, event, event_indexes)
%
% Inputs:
%   signal: Input signal, vector (row or column), in any units.
%   event: Event template in the units of signal, vector (any orientation)
%       centred on its middle sample. Its length must be odd; an
%       even-length template is appended with a zero (with a warning),
%       which keeps the first sample of the second half as its centre.
%   event_indexes: Vector of event sample indexes (1-based, within
%       1..length(signal); samples, not seconds).
%
% Outputs:
%   signal_cancelled: The signal after the subtraction of the template at
%       every event index (same size and units as signal).
%
% Example:
%   % Cancel the average beat of an ECG at its R-peaks:
%   stacked = event_stacker(ecg, r_peaks, 2*round(0.3*fs) + 1);
%   template = robust_weighted_average(stacked);
%   residual = event_canceller(ecg, template, r_peaks);
%
% Revision History:
%   2020: First release (EventCanceller)
%   2026: Renamed from EventCanceller (snake_case; EventCanceller remains as
%       a deprecated wrapper); help text corrected (it described event_stacker);
%       cumulative subtraction: overlapping events are both subtracted (the
%       later event overwrote the earlier subtraction); results unchanged
%       when the events do not overlap; a column signal is accepted (it
%       errored, the row template being subtracted from a column window)
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~isvector(signal)
    error('First input should be a vector');
end

% Odd template length, so that it has a well-defined centre sample
event = event(:)';
if mod(length(event), 2) == 0
    event = cat(2, event, 0);
    warning('event length must be odd. Automatically appended with a 0.');
end
half_len = floor(length(event)/2); % half the window length
center_index = half_len + 1; % center index, with half_len samples on either side
signal_len = length(signal);
signal_cancelled = signal(:)'; % row internally (any input orientation), reshaped at the end

% Subtract the template around each event from the running output (cumulative,
% so overlapping events are all subtracted); at the signal ends the window and
% the template are cropped by the same number of samples
for mm = 1 : length(event_indexes)
    start = max(event_indexes(mm) - half_len, 1); % window start (limited to the signal)
    left_wing_len = event_indexes(mm) - start;
    stop = min(event_indexes(mm) + half_len, signal_len); % window stop (limited to the signal)
    right_wing_len = stop - event_indexes(mm);
    signal_cancelled(start : stop) = signal_cancelled(start : stop) - event(center_index - left_wing_len : center_index + right_wing_len);
end
signal_cancelled = reshape(signal_cancelled, size(signal));
end
