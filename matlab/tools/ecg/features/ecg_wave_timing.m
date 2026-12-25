function t = ecg_wave_timing(fs, start, stop, opts)
% ecg_wave_timing - Timing of ECG points in ms: a duration between two points, or the time of a point from an origin.
%
%   Converts fiducial-point sample indexes to milliseconds: kind 'duration'
%   gives (stop - start) * 1000 / fs, e.g. an interval (PR, QT), a wave
%   duration (QRS onset to offset) or a time to peak (onset to R-peak); kind
%   'time_of' gives (start - origin) * 1000 / fs, the time of a point from a
%   time origin. Timing needs no signal, only fs and the points as sample
%   indexes (1-based, may be fractional; NaN = not measured, which gives NaN).
%   Inputs may be numbers or arrays (one value per beat or per lead); the
%   output has their common size. Points derived from other points (in
%   samples) are computed by ecg_wave_point.
%
% Syntax:
%   ms = ecg_wave_timing(fs, start, stop)
%   ms = ecg_wave_timing(fs, start, kind="time_of", origin=1)
%
% Inputs:
%   fs: Sampling frequency (Hz).
%   start: Sample index of the first point (kind "duration") or of the point (kind
%     "time_of"); a scalar or an array.
%   stop: Sample index of the second point (kind "duration"); [] when not used (Python
%     argument end).
%   Name-Value options:
%   kind: 'duration' (default): (stop - start) in ms (negative when stop is earlier);
%     'time_of': the time of start in ms from origin.
%   origin: Sample index of the time origin (kind "time_of"). Default 1: the first sample
%     of the signal.
%
% Outputs:
%   t: ms, in the common size of the inputs (vectors of one length, in any orientation,
%     give a row vector; a column against a row gives a matrix, as NumPy broadcasting);
%     NaN where a point is NaN.
%   Errors: ecg_wave_timing:kind for an unknown kind, ecg_wave_timing:end when kind
%   "duration" has no stop, ecg_wave_timing:shape for inputs that cannot be expanded to
%   one size.
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/timing.py (duration, interval, time_to_peak, time_of).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Help text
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
    opts.kind (1,:) char = 'duration'
    opts.origin {mustBeNumeric} = 1
end
fs = double(fs);
if ~any(strcmp(opts.kind, {'duration', 'time_of'}))
    error('ecg_wave_timing:kind', 'kind must be ''duration'' or ''time_of''');
end
if strcmp(opts.kind, 'duration')
    if isempty(stop)
        error('ecg_wave_timing:end', 'kind ''duration'' needs end');
    end
    % Expand both points to one size (one value per beat or lead)
    [t0, t1] = broadcast_rows('ecg_wave_timing', start, stop);
    t = (t1 - t0) * 1000 / fs;
    return
end
% Time of a point: its duration from the origin.
[t0, o] = broadcast_rows('ecg_wave_timing', start, opts.origin);
t = (t0 - o) * 1000 / fs;
end
