function [values, index] = rr_interval_series(x, fs, opts)
% rr_interval_series - Beat-interval series of an ECG record: RR, event and per-beat intervals (ms), RR ratios.
%
%   RR intervals, successive intervals of events (e.g. PP), per-beat
%   intervals between two points (PR, QRS, QT), and the RR ratio of every
%   beat against a reference RR.
%
%   Positions are sample indexes (1-based) in the record; fs turns them into
%   ms. A series is two vectors: the values and the index of the beat (or
%   event) each belongs to; an RR interval belongs to the beat that ends it.
%   No threshold is applied: whether a beat is premature is decided by the
%   caller. Reducers are one-liners, e.g. the mean RR mean(values), the
%   sample SD std(values), the range max(values) - min(values).
%
%   Kind 'rr_ratio' compares a beat's RR interval with its surroundings: the
%   interval that ends at the beat (below 1: the beat came early) or the one
%   that starts at it (above 1: a pause after it), over the previous RR
%   interval, a running mean or median of the reference intervals before it,
%   or the mean or median of all of them. keep (e.g. the normal beats) limits
%   the reference intervals to those between two kept beats. Beats with no
%   reference (or a zero reference) are left out of the series.
%
%   See also: hr_from_peaks (one heart rate from an impulse train, median or
%     trimmed-mean RR), ecg_rate, rhythm_regularity
%
% Syntax:
%   [values, index] = rr_interval_series(r_peaks, fs)
%   [values, index] = rr_interval_series(r_peaks, fs, kind='rr', keep=keep)
%   [values, index] = rr_interval_series(times, fs, kind='events')
%   [values, index] = rr_interval_series(first, fs, kind='beat', y=second)
%   [ratio, beat] = rr_interval_series(r_peaks, fs, kind='rr_ratio', reference='median_before', window=3)
%
% Inputs:
%   x: Kinds 'rr' and 'rr_ratio': the R peaks (samples, 1-based); 'events':
%       event times (e.g. P peaks); 'beat': the first point of every beat
%       (e.g. P onset; NaN = no such point in that beat). Any orientation.
%   fs: Sampling frequency (Hz).
%   Name-Value options (defaults in brackets):
%       kind: 'rr': RR intervals (ms), only between two kept beats with keep;
%           'events': successive intervals of x (ms), indexed by event;
%           'beat': per beat y(i) - x(i) (ms), beats with a NaN point left
%           out; 'rr_ratio': per beat its RR interval (which) over a
%           reference RR (reference, window) ['rr'].
%       y: Kind 'beat': the second point of every beat (e.g. QRS onset) [[]].
%       keep: One flag per beat: kinds 'rr', 'beat' (beats kept) and
%           'rr_ratio' (reference intervals only between two kept beats; the
%           interval considered may involve any beat) [[]: all].
%       which: Kind 'rr_ratio': 'preceding' (the interval that ends at the
%           beat; below 1: early) or 'following' (the one that starts at it;
%           above 1: a pause) ['preceding'].
%       reference: Kind 'rr_ratio': 'previous' (the RR interval before the
%           one considered, only when both of its beats are kept; else the
%           beat is left out); 'mean_before' / 'median_before' (the mean /
%           median of the reference intervals that end before it starts, the
%           last window of them); 'mean_all' / 'median_all' (of all reference
%           intervals) ['mean_before'].
%       window: Kind 'rr_ratio': number of reference intervals of a running
%           reference; []: all of them (0 is an error) [[]].
%
% Outputs:
%   values: 1 x m intervals (ms) or ratios.
%   index: 1 x m beat (or event) index (1-based) of each value.
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/rhythm.py (rr_series, event_intervals,
%   beat_intervals, rr_ratio).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Kind 'rr_ratio', reference 'previous': the previous RR interval is
%       a reference only when both of its beats are kept (else the beat is
%       left out), as documented for keep
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs
    opts.kind = 'rr'
    opts.y = []
    opts.keep = []
    opts.which = 'preceding'
    opts.reference = 'mean_before'
    opts.window = []
end

MS_PER_S = 1000.0; % ms per s
KINDS = {'rr', 'events', 'beat', 'rr_ratio'};
kind = opts.kind;
if ~((ischar(kind) && isrow(kind)) || (isstring(kind) && isscalar(kind))) || ~any(strcmp(kind, KINDS))
    error('rr_interval_series:kind', 'kind must be one of %s', strjoin(KINDS, ', '));
end
fs = check_fs(fs, 'rr_interval_series');
t = vec(x);
% RR intervals (between two kept beats) and event intervals are successive differences, each indexed by the
% beat or event that ends it.
if strcmp(kind, 'rr')
    [values, index] = series_of(intervals(fs, t, opts.keep, 'rr_interval_series'));
    return
end
if strcmp(kind, 'events')
    [values, index] = series_of(intervals(fs, t, [], 'rr_interval_series'));
    return
end
% Per beat: second point minus first point; a NaN point (not found in that beat) drops the beat.
if strcmp(kind, 'beat')
    e = vec(opts.y);
    if numel(t) ~= numel(e)
        error('rr_interval_series:y', 'x and y must have one point per beat');
    end
    k = keep_flags(opts.keep, numel(t), 'rr_interval_series');
    i = find(k & ~(isnan(t) | isnan(e)));
    [values, index] = series_of([i(:), ((e(i) - t(i))*MS_PER_S/fs).']);
    return
end
% Kind 'rr_ratio': each beat's preceding or following RR interval over its reference RR.
[values, index] = rr_ratio(fs, t, opts.which, opts.reference, opts.window, opts.keep);
end
