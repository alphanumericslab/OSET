function bpm = ecg_rate(x, fs, opts)
% ecg_rate - Rate (beats or events per minute) from intervals in ms, or from a list of event times by count.
%
%   kind 'interval' gives 60000 / interval for every interval (NaN for a
%   non-positive interval); kind 'count' gives (number of events - 1) x 60000
%   / (time from the first to the last event, ms), NaN with fewer than two
%   events or a zero span. The count rate is the mean rate over the span: n
%   events bound n - 1 intervals.
%
%   Event times are sample indexes (1-based) at the sampling frequency fs
%   (Hz); intervals are in ms; rates in beats per minute.
%
%   See also: hr_from_peaks (the rate from the median or trimmed-mean RR of an
%     impulse train), rr_interval_series
%
% Syntax:
%   bpm = ecg_rate(interval_ms)
%   bpm = ecg_rate(interval_ms, kind='interval')
%   bpm = ecg_rate(times, fs, kind='count')
%
% Inputs:
%   x: Kind 'interval': interval(s) in ms (scalar, vector in any orientation
%       or array); kind 'count': event times (samples), any orientation.
%   fs: Sampling frequency (Hz); required by kind 'count' (an error when []
%       or not positive) [[]].
%   Name-Value options (defaults in brackets):
%       kind: 'interval' (60000 / interval) or 'count' (the rate from the
%           number of events over their span) ['interval'].
%
% Outputs:
%   bpm: Kind 'interval': the rate of every interval (a scalar for a scalar,
%       a row vector for a vector, the shape of x for an array); kind
%       'count': one rate. NaN where it is not defined.
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/rhythm.py (rate, rate_from_count).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumericOrLogical}
    fs = []
    opts.kind = 'interval'
end

MS_PER_S = 1000.0; % ms per s
MS_PER_MIN = 60000.0; % ms per minute
kind = opts.kind;
if ~((ischar(kind) && isrow(kind)) || (isstring(kind) && isscalar(kind))) || ~any(strcmp(kind, {'interval', 'count'}))
    error('ecg_rate:kind', 'kind must be ''interval'' or ''count''');
end
% Interval: 60000 / interval, element by element; a vector gives a row vector.
if strcmp(kind, 'interval')
    v = double(x);
    if isvector(v)
        v = reshape(v, 1, []);
    end
    bpm = rate(v);
    return
end
% Count: n - 1 intervals over the span from the first to the last event; no span with fewer than two events.
fs = check_fs(fs, 'ecg_rate');
t = vec(x);
if numel(t) < 2
    bpm = NaN;
    return
end
span_ms = (t(end) - t(1))*MS_PER_S/fs;
if span_ms == 0
    bpm = NaN; % all events at one time: no rate
else
    bpm = (numel(t) - 1)*MS_PER_MIN/span_ms;
end
end
