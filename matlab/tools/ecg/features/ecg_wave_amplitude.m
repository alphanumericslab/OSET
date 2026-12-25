function a = ecg_wave_amplitude(ecg, fs, start, stop, opts)
% ecg_wave_amplitude - Amplitude of one ECG lead at a point or over a window, against a reference level.
%
%   A neutral measurement layer for ECG waves: given points or window bounds
%   (e.g. from a delineation), it reads the signal at a point (with an
%   offset in ms or a fraction of the RR interval, e.g. the ST level at
%   J + 80 ms), at a fraction of a segment, the difference between two
%   points, the extreme in a window (e.g. an R or T wave amplitude), the
%   peak-to-peak value, the time-weighted mean over a window and the
%   deviation from the chord of a segment (e.g. the concavity of the ST
%   segment). The reference level (ref) is the signal's zero, a constant
%   (e.g. the isoelectric level) or a line (e.g. a PR-segment baseline from
%   ecg_reference_level), extended beyond its points.
%
%   The signal is a straight line between samples, so a point may be a
%   fractional sample index and the value there is linearly interpolated.
%   The function never searches for a point: a window's bounds are always
%   given. On the piecewise-linear signal the extreme of a window lies on
%   one of its knots (the two ends and the whole samples between them), so
%   only the knots are read; on a tie the first knot in time is kept. The
%   mean is the signed area of ecg_wave_area over the window length.
%
%   Points are 1-based sample indexes; amplitudes are in the unit of ecg.
%
%   See also: ecg_wave_area, ecg_reference_level, ecg_wave_point, ecg_fiducials_avg_amp
%
% Syntax:
%   a = ecg_wave_amplitude(ecg, fs, start)
%   a = ecg_wave_amplitude(ecg, fs, start, stop, kind=..., ref=..., offset_ms=..., ...
%                          rr_fraction=..., rr_ms=..., fraction=..., extreme=...)
%
% Inputs:
%   ecg: One lead (a vector of any orientation), e.g. an average beat.
%   fs: Sampling frequency (Hz).
%   start: Sample index (1-based, may be fractional; NaN or [] = missing) of the point, or
%     the window start.
%   stop: Sample index of the window end (all kinds but "value"); default [] (Python
%     argument end).
%   Name-Value options:
%   kind:
%     'value' (default)  the signal at start + offset_ms + rr_fraction x rr_ms, minus the
%                        level there (e.g. J + 80 ms, or J + RR/16 with rr_fraction=1/16);
%     'fraction'         the signal at start + fraction (stop - start), minus the level
%                        (0.5: midpoint);
%     'difference'       the signal at stop minus the signal at start (no reference level);
%     'extreme'          the extreme against the level in [start, stop] (see extreme);
%     'peak_to_peak'     highest minus lowest value in [start, stop] (no reference level);
%     'mean'             time-weighted mean of the signal minus the level over [start, stop];
%     'chord_deviation'  the signal at start + fraction (stop - start) minus the chord from
%                        start to stop (positive when the signal bulges above it).
%   ref: Reference level: [] (the signal's zero, default), a constant, or the line
%     [v0, t0, slope] of ecg_reference_level(kind="line"). NaN = missing.
%   offset_ms: ms added to the point (kind "value"). Default 0.
%   rr_fraction: Fraction of rr_ms added to the point (kind "value"); needs rr_ms. Default
%     [] (none).
%   rr_ms: RR interval (ms) for rr_fraction. Default [].
%   fraction: Position in the segment for kinds "fraction" and "chord_deviation". Default
%     0.5.
%   extreme: For kind "extreme": 'abs' (default), the value farthest from the level
%     (signed); 'max', the highest; 'min', the lowest.
%
% Outputs:
%   a: Amplitude in the unit of ecg; NaN when a point or the level is missing, a point lies
%     outside the signal or the window is reversed.
%
% Notes:
%   Invalid options raise the errors ecg_wave_amplitude:kind, :extreme,
%   :rr_ms and :ref, with the messages of the Python version.
%
% Example:
%   % ST deviation at J + 80 ms against a PR-segment baseline, and the R
%   % amplitude, on an average beat (fiducial points from a delineation)
%   lvl = ecg_reference_level(beat, fs, p_off, qrs_on, kind="line");
%   st80 = ecg_wave_amplitude(beat, fs, j_point, ref=lvl, offset_ms=80);
%   r_amp = ecg_wave_amplitude(beat, fs, qrs_on, qrs_off, kind="extreme", extreme="max", ref=lvl);
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/amplitude.py (value_at, value_at_fraction, difference, extreme,
%   peak_to_peak, mean_value, chord_deviation).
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
    fs (1,1) {mustBeNumeric}
    start {mustBeNumeric}
    stop {mustBeNumeric} = []
    opts.kind (1,:) char = 'value'
    opts.ref {mustBeNumeric} = []
    opts.offset_ms (1,1) {mustBeNumeric} = 0
    opts.rr_fraction {mustBeNumeric} = []
    opts.rr_ms {mustBeNumeric} = []
    opts.fraction (1,1) {mustBeNumeric} = 0.5
    opts.extreme (1,:) char = 'abs'
end
kinds = {'value', 'fraction', 'difference', 'extreme', 'peak_to_peak', 'mean', 'chord_deviation'};
kind = opts.kind;
if ~any(strcmp(kind, kinds))
    error('ecg_wave_amplitude:kind', 'kind must be one of %s', strjoin(kinds, ', '));
end
if ~any(strcmp(opts.extreme, {'max', 'min', 'abs'}))
    error('ecg_wave_amplitude:extreme', 'extreme must be ''max'', ''min'' or ''abs''');
end
if ~isempty(opts.rr_fraction) && isempty(opts.rr_ms)
    error('ecg_wave_amplitude:rr_ms', 'rr_fraction needs rr_ms (the RR interval in ms)');
end
fs = double(fs);
x = double(ecg(:)).';
% Reference level as a line [v0, t0, slope] (empty when missing).
lvl = piecewise_level(opts.ref, 'ecg_wave_amplitude');
if strcmp(kind, 'value')
    a = value_at(x, fs, start, lvl, opts.offset_ms, opts.rr_fraction, opts.rr_ms);
    return
end
% A point at a fraction of the segment; for the chord deviation the level is the chord, the line through the
% signal at start and stop (positive where the signal bulges above it).
if any(strcmp(kind, {'fraction', 'chord_deviation'}))
    if piecewise_missing(start) || piecewise_missing(stop)
        a = NaN;
        return
    end
    if strcmp(kind, 'chord_deviation')
        lvl = piecewise_level(ecg_reference_level(x, fs, start, stop, kind='line'), 'ecg_wave_amplitude');
    end
    t0 = double(start);
    t1 = double(stop);
    a = value_at(x, fs, t0 + opts.fraction * (t1 - t0), lvl, 0, [], []);
    return
end
% Difference of the raw signal at the two points: no reference level.
if strcmp(kind, 'difference')
    zero = piecewise_level([], 'ecg_wave_amplitude');
    a = value_at(x, fs, stop, zero, 0, [], []) - value_at(x, fs, start, zero, 0, [], []);
    return
end
% Mean: the signed area (unit x ms) over the window length (ms); a zero-length window is its one point.
if strcmp(kind, 'mean')
    area = ecg_wave_area(x, fs, start, stop, mode='signed', ref=opts.ref);
    [ok, t0, t1] = piecewise_window(x, start, stop);
    if isempty(lvl) || ~ok
        a = NaN;
        return
    end
    if t1 == t0
        a = value_at(x, fs, t0, lvl, 0, [], []);
        return
    end
    a = area / ((t1 - t0) * 1000 / fs);
    return
end
% Peak to peak is read on the raw signal: no reference level.
if strcmp(kind, 'peak_to_peak')
    lvl = piecewise_level([], 'ecg_wave_amplitude');
end
% Extreme or peak to peak over the window, read on its knots.
[ok, t0, t1] = piecewise_window(x, start, stop);
if isempty(lvl) || ~ok
    a = NaN;
    return
end
if strcmp(kind, 'peak_to_peak')
    a = wave_extreme(x, t0, t1, lvl, 'max') - wave_extreme(x, t0, t1, lvl, 'min');
    return
end
a = wave_extreme(x, t0, t1, lvl, opts.extreme);
end

function v = value_at(x, fs, at, lvl, offset_ms, rr_fraction, rr_ms)
% Signal minus level at the sample index at + offset_ms + rr_fraction x rr_ms; NaN when an input is missing
% or the point lies outside the signal.
v = NaN;
if isempty(lvl) || piecewise_missing(at) || (~isempty(rr_fraction) && piecewise_missing(rr_ms))
    return
end
% The shifts are in ms; convert them to samples.
t = double(at) + offset_ms * fs / 1000;
if ~isempty(rr_fraction)
    t = t + rr_fraction * double(rr_ms) * fs / 1000;
end
if ~piecewise_inside(x, t)
    return
end
v = piecewise_sample(x, t) - piecewise_level_at(lvl, t);
end
