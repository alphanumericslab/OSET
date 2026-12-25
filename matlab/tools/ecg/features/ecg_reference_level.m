function lvl = ecg_reference_level(ecg, fs, start, stop, opts)
% ecg_reference_level - Reference level of an ECG lead (the baseline an amplitude, area or wave split is measured against): the signal at a point, its mean or median over a segment, or the straight line between two points.
%
%   The lead is read as a straight line between samples, so every level is
%   exact for that piecewise-linear signal and points may be fractional
%   sample indexes (e.g. delineated fiducial points):
%     'point'  the signal at start + offset_ms, by linear interpolation (e.g.
%              the level at QRS onset);
%     'mean'   the time-weighted mean over [start, stop]: the trapezoid area
%              over the knots of the segment (its two ends and every whole
%              sample between them) divided by its length (e.g. the PR or TP
%              segment);
%     'median' the median of the signal at those knots (robust to a spike in
%              the segment);
%     'line'   the straight line through the signal at start and stop,
%              returned as [v0, t0, slope]: a baseline that follows a drift
%              (e.g. between the PR and the TP segments). It is accepted as
%              ref= by ecg_wave_amplitude, ecg_wave_area, ecg_qrs_wave_labels
%              and ecg_wave_peaks.
%   The level is in the unit of the signal. Which level a measurement uses is
%   the caller's choice; nothing here picks one.
%
% Syntax:
%   lvl = ecg_reference_level(ecg, fs, start)
%   lvl = ecg_reference_level(ecg, fs, start, stop, kind=..., offset_ms=...)
%
% Inputs:
%   ecg: One lead (a vector of any orientation), e.g. an average beat; read as a straight
%     line between samples.
%   fs: Sampling frequency (Hz).
%   start: Sample index (1-based, may be fractional; NaN or [] = missing) of the point
%     ("point") or of the segment start.
%   stop: Sample index of the segment end ("mean", "median", "line"); default [] (Python
%     argument end).
%   Name-Value options:
%   kind: 'point' (default), 'mean', 'median' or 'line' (see above).
%   offset_ms: ms added to start for kind "point". Default 0.
%
% Outputs:
%   lvl: The level in the unit of ecg; for kind "line" the row [v0, t0, slope] of the line
%     v0 + slope (t - t0), t in samples (t0 1-based). NaN (or [NaN NaN NaN]) when a point
%     is missing, lies outside the signal, the segment is reversed, or the two points of
%     the line coincide.
%   Errors: ecg_reference_level:kind for an unknown kind.
%
% Example:
%   % ST level at J + 80 ms against the mean of the PR segment (1-based fiducials)
%   pr = ecg_reference_level(ecg, fs, p_off, qrs_on, kind="mean");
%   st80 = ecg_wave_amplitude(ecg, fs, j, kind="value", offset_ms=80, ref=pr);
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/levels.py (at_point, mean_over, median_over, line_between,
%   level_value).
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
    opts.kind (1,:) char = 'point'
    opts.offset_ms (1,1) {mustBeNumeric} = 0
end
kinds = {'point', 'mean', 'median', 'line'};
kind = opts.kind;
if ~any(strcmp(kind, kinds))
    error('ecg_reference_level:kind', 'kind must be one of %s', strjoin(kinds, ', '));
end
fs = double(fs);
x = double(ecg(:)).';
nan_line = [NaN, NaN, NaN];
% Point: the signal at start + offset_ms (offset converted to samples).
if strcmp(kind, 'point')
    lvl = NaN;
    if piecewise_missing(start)
        return
    end
    t = double(start) + opts.offset_ms * fs / 1000;
    if piecewise_inside(x, t)
        lvl = piecewise_sample(x, t);
    end
    return
end
% Line through the signal at start and stop, extended beyond them; it may slope either way (stop before
% start is allowed), but two coinciding points define no line.
if strcmp(kind, 'line')
    lvl = nan_line;
    if piecewise_missing(start) || piecewise_missing(stop)
        return
    end
    t0 = double(start);
    t1 = double(stop);
    if ~(piecewise_inside(x, t0) && piecewise_inside(x, t1)) || t1 == t0
        return
    end
    v0 = piecewise_sample(x, t0);
    v1 = piecewise_sample(x, t1);
    lvl = [v0, t0, (v1 - v0) / (t1 - t0)];
    return
end
% Mean and median need a segment on the signal in time order; a zero-length segment is its one point.
% Both read the signal at the knots of the segment: its two ends and every whole sample between them.
[ok, t0, t1] = piecewise_window(x, start, stop);
if ~ok
    lvl = NaN;
    return
end
if t1 == t0
    lvl = piecewise_sample(x, t0);
    return
end
pts = piecewise_breakpoints(t0, t1);
vals = zeros(1, numel(pts));
for i = 1 : numel(pts)
    vals(i) = piecewise_sample(x, pts(i));
end
% Mean: the trapezoid area over the knots divided by the length, exact for the piecewise-linear signal.
if strcmp(kind, 'mean')
    area = 0;
    for i = 1 : numel(pts) - 1
        area = area + (vals(i) + vals(i + 1)) / 2 * (pts(i + 1) - pts(i));
    end
    lvl = area / (t1 - t0);
    return
end
% Median of the knot values: the middle one, or the mean of the two middle ones for an even count.
vals = sort(vals);
n = numel(vals);
if mod(n, 2)
    lvl = vals((n + 1) / 2);
else
    lvl = (vals(n / 2) + vals(n / 2 + 1)) / 2;
end
end
