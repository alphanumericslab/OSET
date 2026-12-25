function [starts, lengths] = rhythm_runs(x, opts)
% rhythm_runs - Runs in per-beat sequences of an ECG record, as (first beat, length) pairs.
%
%   Runs of consecutive flagged beats, repeating cycles (every n-th beat
%   flagged: bigeminy, trigeminy), monotone runs of a series (e.g.
%   lengthening PR), and runs followed by a flagged beat.
%
%   Counts are one-liners on the output: the number of runs of length 2 to 4
%   nnz(lengths >= 2 & lengths <= 4), the longest run max([0, lengths]), the
%   cycles of the repeating stretches sum(cycles), the number of flagged
%   beats nnz(flags), the most frequent value of a series mode(x) (the
%   smallest on ties), the number of distinct labels numel(unique(labels)).
%
%   No threshold is applied and nothing here knows a beat's origin: what is
%   flagged is the caller's choice. E.g. kind 'monotone' on per-beat PR
%   intervals finds the runs that lengthen beat after beat, and kind
%   'followed_by' keeps those followed by a flagged beat (e.g. one that
%   arrives after a long RR interval). Beats are 1-based indexes in the
%   per-beat sequence; a run is (first beat, length), the length in beats
%   (cycles for kind 'repeating', values for kind 'monotone').
%
%   See also: rhythm_repeat_period, rr_interval_series
%
% Syntax:
%   [starts, lengths] = rhythm_runs(flags)
%   [starts, lengths] = rhythm_runs(flags, kind='flags')
%   [starts, cycles] = rhythm_runs(flags, kind='repeating', period=2)
%   [starts, lengths] = rhythm_runs(values, kind='monotone', index=idx, increasing=true, tol=0)
%   [starts, lengths] = rhythm_runs(flags, kind='followed_by', runs={starts, lengths})
%
% Inputs:
%   x: Per-beat flags (logical; a nonzero number, NaN included, is true) for
%       kinds 'flags', 'repeating' and 'followed_by' (the flags of the beat
%       after a run); the series values for kind 'monotone'. Any orientation.
%   Name-Value options (defaults in brackets):
%       kind: 'flags': runs of consecutive true; 'repeating': stretches where
%           every period-th beat is flagged and the beats between are not
%           (one cycle: period - 1 unflagged beats, then a flagged one), of at
%           least min_cycles cycles, not overlapping, as (start, cycles);
%           'monotone': runs of consecutive beats (index differs by 1) over
%           which the series rises (increasing) or falls by more than tol, of
%           at least two values, as (first beat, number of values);
%           'followed_by': the runs of runs whose next beat (start + length)
%           is flagged in x ['flags'].
%       period: Cycle length (beats, >= 2) of kind 'repeating' [2].
%       min_cycles: Fewest cycles of a stretch (kind 'repeating') [1: no
%           restriction, any one cycle counts; the count a criterion prints is
%           the caller's to give].
%       index: Beat index of every value (kind 'monotone') [[]: 1, 2, 3, ...].
%       increasing: Kind 'monotone': rising (true) or falling runs [true].
%       tol: Kind 'monotone': the smallest step, in the series unit [0].
%       runs: {starts, lengths} (or a 2 x m matrix [starts; lengths]) of the
%           runs for kind 'followed_by' (from kinds 'flags' or 'monotone';
%           1-based starts) [[]].
%
% Outputs:
%   starts: 1 x m first beat of every run (1-based; for kind 'monotone' the
%       index value of its first value).
%   lengths: 1 x m length in beats (cycles for kind 'repeating', values for
%       'monotone').
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/rhythm.py (runs, count_true, count_runs,
%   longest_run, repeating, repeating_cycles, repeating_stretches,
%   monotone_runs) and more_beatpatterns.py (longest_repeating,
%   runs_followed_by, count_runs_followed_by, longest_run_followed_by).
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
    opts.kind = 'flags'
    opts.period (1,1) double = 2
    opts.min_cycles (1,1) double = 1 % cycles: default of kind 'repeating' (rhythm.repeating); 1 is no restriction
    opts.index = []
    opts.increasing (1,1) logical = true
    opts.tol (1,1) double = 0.0
    opts.runs = []
end

KINDS = {'flags', 'repeating', 'monotone', 'followed_by'};
MIN_PERIOD = 2; % beats: the shortest cycle of kind 'repeating'
kind = opts.kind;
if ~((ischar(kind) && isrow(kind)) || (isstring(kind) && isscalar(kind))) || ~any(strcmp(kind, KINDS))
    error('rhythm_runs:kind', 'kind must be one of %s', strjoin(KINDS, ', '));
end
if strcmp(kind, 'monotone')
    values = vec(x);
    if isempty(opts.index)
        idx = 1 : numel(values);
    else
        idx = fix(vec(opts.index)); % Python int() truncates toward zero
    end
    if numel(idx) ~= numel(values)
        error('rhythm_runs:index', 'index must have one item per value');
    end
    [starts, lengths] = run_pairs(monotone(values, idx, opts.increasing, opts.tol));
    return
end
f = reshape(x, 1, []) ~= 0; % Python bool(): NaN is true
if strcmp(kind, 'flags')
    [starts, lengths] = run_pairs(runs(f));
    return
end
if strcmp(kind, 'repeating')
    if opts.period < MIN_PERIOD
        error('rhythm_runs:period', 'period must be at least 2');
    end
    [starts, lengths] = run_pairs(repeating(f, opts.period, opts.min_cycles));
    return
end
if isempty(opts.runs)
    error('rhythm_runs:runs', 'kind ''followed_by'' needs runs=(starts, lengths)');
end
% Followed by: keep the runs whose next beat (start + length) exists and is flagged.
if iscell(opts.runs)
    s = fix(vec(opts.runs{1}));
    k = fix(vec(opts.runs{2}));
else
    s = fix(vec(opts.runs(1, :))); % a 2 x m matrix [starts; lengths]
    k = fix(vec(opts.runs(2, :)));
end
n = numel(f);
nxt = s + k; % the 1-based beat after a run
keep = false(size(s));
for m = 1 : numel(s)
    keep(m) = nxt(m) >= 1 && nxt(m) <= n && f(nxt(m));
end
[starts, lengths] = run_pairs([s(keep).', k(keep).']);
end
