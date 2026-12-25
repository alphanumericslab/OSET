function [n_peaks, times, amps] = ecg_wave_peaks(ecg, fs, start, stop, opts)
% ecg_wave_peaks - Separate peaks inside one ECG wave on one side of a reference level: how often the wave changes direction without leaving its side (e.g. a notched R wave has two peaks), with their times and amplitudes.
%
%   The lead is read as a straight line between samples, so its local extremes in the
%   window [start, stop] lie on the knots (the two ends and every whole sample between
%   them). A peak is a local extreme on the side sign (+1 above the level, -1 below), i.e.
%   a positive local maximum of (signal - level) x sign. Two neighbouring peaks are
%   separate when the signal between them comes back towards the level by more than
%   min_dip (amplitude unit) from the lower of the two;
%   otherwise they are one peak (the higher one; the smallest dip is merged first). A flat
%   top is one peak, at its first knot. The wave's bounds are given, never searched for.
%
%   Differs from wave_notches (kept apart on purpose): this counts the separate peaks of a
%   wave and reads their amplitudes, merging peaks whose dip is at most min_dip; wave_notches
%   describes the notches (depth, the two maxima, interval), slurs (slope ratio) and plateau
%   of a wave with its own thresholds, on whole samples.
%
%   With min_dip = 0 every true change of direction separates two peaks. Which smallest dip
%   counts is the caller's choice. Bounds and peak times are 1-based sample indexes;
%   amplitudes are in the unit of ecg.
%
% Syntax:
%   [n, times, amps] = ecg_wave_peaks(ecg, fs, start, stop)
%   [n, times, amps] = ecg_wave_peaks(ecg, fs, start, stop, sign=..., ref=..., min_dip=..., absent=...)
%
% Inputs:
%   ecg: One lead (a vector of any orientation), e.g. an average beat.
%   fs: Sampling frequency (Hz); kept for the common signature of the wave functions.
%   start, stop: Sample indexes (1-based, may be fractional; NaN or [] = not delineated) of
%     the wave's bounds (stop is the Python argument end).
%   Name-Value options:
%   sign: The side of the level: +1 above (default), -1 below.
%   ref: Reference level: [] (zero, default), a constant, or the line [v0, t0, slope] of
%     ecg_reference_level(kind="line").
%   min_dip: Smallest dip (amplitude unit, >= 0) that separates two peaks. Default 0.
%   absent: True when the wave is absent (looked for, not there): 0 peaks. Default false.
%
% Outputs:
%   n_peaks: Number of separate peaks; 0 for an absent wave; NaN for a NaN bound or level
%     (not delineated), or a window outside the signal or reversed.
%   times: Sample indexes (1-based) of the peaks, in time order (row vector).
%   amps: Amplitudes of the peaks, signed, against the level (the n-th peak of a notched
%     wave is amps(n)) (row vector).
%   Errors: ecg_wave_peaks:sign, :min_dip and :ref, with the messages of the Python version.
%
% Example:
%   % Peaks of the R wave of an average beat (uV) above its isoelectric level; dips of
%   % 30 uV or less do not split the wave, so a notched R with a deeper notch gives two peaks
%   [n, times, amps] = ecg_wave_peaks(beat, fs, r_on, r_off, sign=1, ref=iso_level, min_dip=30);
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/more_wavepeaks.py (count_peaks, nth_peak).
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
    ecg {mustBeNumeric}
    fs (1,1) {mustBeNumeric} %#ok<INUSA>
    start {mustBeNumeric}
    stop {mustBeNumeric}
    opts.sign (1,1) {mustBeNumeric} = 1
    opts.ref {mustBeNumeric} = []
    opts.min_dip (1,1) {mustBeNumeric} = 0
    opts.absent (1,1) logical = false
end
% Arguments that have no meaningful reading are errors, not NaN results.
sgn = opts.sign;
if ~(sgn == 1 || sgn == -1)
    error('ecg_wave_peaks:sign', 'sign must be +1 (above the level) or -1 (below it)');
end
if opts.min_dip < 0
    error('ecg_wave_peaks:min_dip', 'min_dip must not be negative');
end
times = zeros(1, 0);
amps = zeros(1, 0);
% An absent wave has no peak (0); a missing bound or level, or an unusable window, is not measured (NaN).
if opts.absent
    n_peaks = 0;
    return
end
x = double(ecg(:)).';
lvl = piecewise_level(opts.ref, 'ecg_wave_peaks');
[ok, t0, t1] = piecewise_window(x, start, stop);
if isempty(lvl) || ~ok
    n_peaks = NaN;
    return
end
[times, v] = peaks(x, t0, t1, lvl, sgn, opts.min_dip);
n_peaks = numel(times);
% Amplitudes back to signed values against the level (undo the sign flip).
amps = v * sgn;
end

function [times, vals] = peaks(x, t0, t1, lvl, sgn, min_dip)
% peaks - Sample indexes, and values of (signal - level) x sign, of the separate peaks of the window [t0, t1] on the
% side sign, in time order: the local maxima on the knots, then the merging of neighbours whose dip is at most
% min_dip.
% Work on (signal - level) x sign, so the peaks on either side are maxima.
pts = piecewise_breakpoints(t0, t1);
n = numel(pts);
v = zeros(1, n);
for i = 1 : n
    v(i) = (piecewise_sample(x, pts(i)) - piecewise_level_at(lvl, pts(i))) * sgn;
end
% Candidates: local maxima on the knots that lie on the side sign (v > 0); a run of equal values (a flat top)
% is one maximum, at its first knot; a window of one knot has no peak.
cand = zeros(1, 0);
i = 1;
while i <= n
    j = i;
    while j + 1 <= n && v(j + 1) == v(i)
        j = j + 1;
    end
    left_lower = i == 1 || v(i - 1) < v(i);
    right_lower = j == n || v(j + 1) < v(i);
    if left_lower && right_lower && v(i) > 0 && n > 1
        cand(end + 1) = i; %#ok<AGROW>
    end
    i = j + 1;
end
% Merge neighbours, the smallest dip first, while that dip (from the lower of the two peaks down to the valley
% between them) is at most min_dip; the merged peak is the higher one (the earlier one on a tie). Merging the
% smallest dip first makes the result independent of the order in which neighbours are visited.
while numel(cand) > 1
    dips = zeros(1, numel(cand) - 1);
    for m = 1 : numel(cand) - 1
        a = cand(m);
        b = cand(m + 1);
        dips(m) = py_min([v(a), v(b)]) - py_min(v(a : b));
    end
    k = py_argmin(dips);
    if dips(k) > min_dip
        break
    end
    a = cand(k);
    b = cand(k + 1);
    if v(a) >= v(b)
        keep = a;
    else
        keep = b;
    end
    cand = [cand(1 : k - 1), keep, cand(k + 2 : end)];
end
times = pts(cand);
vals = v(cand);
end

function m = py_min(v)
% py_min - The smallest value as Python's min: the first value, replaced only by a strictly smaller one (NaN as Python).
m = v(1);
for i = 2 : numel(v)
    if v(i) < m
        m = v(i);
    end
end
end

function k = py_argmin(v)
% py_argmin - Index of the first smallest value, as Python's min over the indexes keyed by the values.
k = 1;
for i = 2 : numel(v)
    if v(i) < v(k)
        k = i;
    end
end
end
