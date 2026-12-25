function k = ecg_wave_point(fs, start, stop, opts)
% ecg_wave_point - New ECG points (sample indexes) derived from delineated points: a shift, a fraction of a segment, or the extreme of a lead in a window.
%
%   Builds the measurement points that ECG criteria define relative to the
%   delineated fiducials:
%   - kind "shift": a point shifted by a time in ms and/or by a fraction of
%     the RR interval, e.g. J + 80 ms (ST measurement point) or J + RR/16;
%     the shifts are converted from ms to samples (x fs / 1000).
%   - kind "fraction": the point at a given fraction of a segment, by
%     linear interpolation between its ends, e.g. the ST-segment midpoint.
%   - kind "extreme_index": the sample index of the extreme of one lead in
%     a window, against a reference level (zero, a constant or a baseline
%     line), the same knot as ecg_wave_amplitude(kind="extreme") reports.
%     The lead is read as a straight line between samples, so the
%     candidates are the window ends (interpolated) and the whole samples
%     between them.
%
%   Points are 1-based sample indexes, fractional where needed; NaN = not measured, which
%   gives NaN. For kinds "shift" and "fraction" the inputs may be arrays; the output has
%   their common size.
%
% Syntax:
%   k = ecg_wave_point(fs, start, kind="shift", ms=80)
%   k = ecg_wave_point(fs, start, stop, kind="fraction", fraction=0.5)
%   k = ecg_wave_point(fs, start, stop, kind="extreme_index", ecg=x, ref=[], extreme="abs")
%
% Inputs:
%   fs: Sampling frequency (Hz).
%   start: Sample index of the point (kind "shift") or of the segment or window start.
%   stop: Sample index of the segment or window end (kinds "fraction" and
%     "extreme_index"); [] when not used (Python argument end).
%   Name-Value options:
%   kind: 'shift' (default): start + ms + rr_fraction x rr_ms; 'fraction':
%     start + fraction (stop - start) (0.5 is the midpoint); 'extreme_index': the sample
%     index of the extreme of ecg against ref in [start, stop] (the first one if several are
%     equal).
%   ms: Shift in ms (kind "shift"). Default 0.
%   rr_fraction: Shift as a fraction of rr_ms (kind "shift"); needs rr_ms. Default [] (none).
%   rr_ms: RR interval (ms) for rr_fraction; a scalar or an array.
%   fraction: Position in the segment (kind "fraction"). Default 0.5.
%   ecg: One lead (kind "extreme_index"), a vector of any orientation.
%   ref: Reference level (kind "extreme_index"): [] (zero, default), a constant, or the
%     line [v0, t0, slope] of ecg_reference_level(kind="line").
%   extreme: 'abs' (default), 'max' or 'min': the value farthest from the level, the
%     highest or the lowest.
%
% Outputs:
%   k: Sample index (1-based), in the common size of the inputs (vectors of one length, in
%     any orientation, give a row vector; a column against a row gives a matrix, as NumPy
%     broadcasting); NaN where a point is NaN, or (kind "extreme_index") the level is NaN,
%     the window lies outside the signal or is reversed.
%   Errors: ecg_wave_point:kind, :rr_ms, :end, :ecg, :extreme and :shape, with the
%   messages of the Python version.
%
% Example:
%   % ST measurement point J + 80 ms and the ST midpoint, at 500 Hz
%   k_st = ecg_wave_point(500, j_point, kind="shift", ms=80);
%   k_mid = ecg_wave_point(500, j_point, t_onset, kind="fraction", fraction=0.5);
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/timing.py (shift, fraction_point) and amplitude.py
%   (extreme_index).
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
    fs (1,1) {mustBeNumeric}
    start {mustBeNumeric}
    stop {mustBeNumeric} = []
    opts.kind (1,:) char = 'shift'
    opts.ms (1,1) {mustBeNumeric} = 0
    opts.rr_fraction {mustBeNumeric} = []
    opts.rr_ms {mustBeNumeric} = []
    opts.fraction (1,1) {mustBeNumeric} = 0.5
    opts.ecg {mustBeNumeric} = []
    opts.ref {mustBeNumeric} = []
    opts.extreme (1,:) char = 'abs'
end
fs = double(fs);
kinds = {'shift', 'fraction', 'extreme_index'};
if ~any(strcmp(opts.kind, kinds))
    error('ecg_wave_point:kind', 'kind must be one of %s', strjoin(kinds, ', '));
end
% Shift: the point plus ms and plus a fraction of the RR interval, both converted from ms to samples.
if strcmp(opts.kind, 'shift')
    k = double(start) + opts.ms * fs / 1000;
    if ~isempty(opts.rr_fraction)
        if isempty(opts.rr_ms)
            error('ecg_wave_point:rr_ms', 'rr_fraction needs rr_ms (the RR interval in ms)');
        end
        [k, rr] = broadcast_rows('ecg_wave_point', k, opts.rr_ms);
        k = k + opts.rr_fraction * rr * fs / 1000;
    end
    [k] = broadcast_rows('ecg_wave_point', k);
    return
end
if isempty(stop)
    error('ecg_wave_point:end', 'kind ''%s'' needs end', opts.kind);
end
% Fraction: linear position in the segment (0 the start, 1 the end).
if strcmp(opts.kind, 'fraction')
    [t0, t1] = broadcast_rows('ecg_wave_point', start, stop);
    k = t0 + opts.fraction * (t1 - t0);
    return
end
if isempty(opts.ecg)
    error('ecg_wave_point:ecg', 'kind ''extreme_index'' needs ecg');
end
if ~any(strcmp(opts.extreme, {'max', 'min', 'abs'}))
    error('ecg_wave_point:extreme', 'extreme must be ''max'', ''min'' or ''abs''');
end
% Extreme index: the knot of the extreme that ecg_wave_amplitude(kind="extreme") returns;
% a missing level or an unusable window (missing, outside the signal or reversed) gives NaN.
x = double(opts.ecg(:)).';
lvl = piecewise_level(opts.ref, 'ecg_wave_point');
[ok, t0, t1] = piecewise_window(x, start, stop);
if isempty(lvl) || ~ok
    k = NaN;
    return
end
[~, k] = wave_extreme(x, t0, t1, lvl, opts.extreme);
end
