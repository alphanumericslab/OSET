function s = ecg_wave_slope(ecg, fs, start, stop, opts)
% ecg_wave_slope - Slope of the line between two points of one ECG lead (amplitude unit per ms), or its angle in degrees as drawn on paper.
%
%   The slope is the rise of the raw signal between the two points divided
%   by the time between them, (x(stop) - x(start)) / ((stop - start) * 1000 / fs),
%   in amplitude unit per ms (no reference level is subtracted). Points are
%   1-based sample indexes, fractional where needed: the signal is taken as
%   a straight line between samples (linear interpolation).
%
%   kind "angle" gives the angle the same line makes on ECG paper, which
%   depends on the paper scale: atan((rise in mV x mm_per_mv) / (run in s x
%   mm_per_s)), between -90 and +90 degrees (standard paper: 10 mm/mV and
%   25 mm/s). amplitude_per_mv is 1 for a signal in mV and 1000 for uV. With
%   ecg = [] and kind "angle", the rise (amplitude unit) and run (ms) are
%   given directly as start and stop. Typical uses are the ST-segment slope
%   (e.g. between the J point and J + 80 ms) and the upstroke or downstroke
%   slope of the QRS complex or the T wave.
%
% Syntax:
%   s = ecg_wave_slope(ecg, fs, start, stop)
%   deg = ecg_wave_slope(ecg, fs, start, stop, kind="angle", mm_per_mv=10, mm_per_s=25, ...
%                        amplitude_per_mv=1)
%
% Inputs:
%   ecg: One lead (a vector of any orientation), in any amplitude unit (the unit of the
%     slope; for kind "angle" set amplitude_per_mv to match); [] with kind "angle": start
%     is the rise (unit of ecg) and stop the run (ms) (Python ecg=None).
%   fs: Sampling frequency (Hz).
%   start, stop: Sample indexes (1-based, may be fractional; NaN or [] = missing) of the two
%     points (stop is the Python argument end).
%   Name-Value options:
%   kind: 'slope' (default, amplitude unit per ms) or 'angle' (degrees on paper).
%   mm_per_mv, mm_per_s: Paper gain (mm/mV) and speed (mm/s) for kind "angle" (standard
%     paper: 10 and 25). Default [] (required for kind "angle").
%   amplitude_per_mv: The size of 1 mV in the amplitude unit of ecg (unit of ecg per mV),
%     used by kind "angle" only to convert the rise to mV before the paper gain
%     (rise in mV = rise / amplitude_per_mv): 1 for ecg in mV, 1000 for ecg in uV,
%     1e-3 for ecg in V. The paper gain mm_per_mv is defined per mV, so the angle needs
%     this conversion; kind "slope" ignores it (its output is in the unit of ecg per
%     ms). Default 1 (ecg in mV); with ecg in uV, pass amplitude_per_mv=1000.
%
% Outputs:
%   s: The slope (amplitude unit / ms) or the angle (degrees); NaN when a point is missing
%     or outside the signal, or the two points coincide.
%
% Notes:
%   Errors: ecg_wave_slope:kind for an unknown kind, ecg_wave_slope:paper when kind "angle"
%   is used without the paper scale, ecg_wave_slope:ecg when ecg is empty with kind "slope".
%   When stop is before start, the angle is still that of the line between the two points
%   (-90 to +90 degrees).
%
% Example:
%   % ST slope (uV/ms) of a lead sampled at 500 Hz, from the J point j to J + 80 ms
%   st_slope = ecg_wave_slope(ecg, 500, j, j + 0.080 * 500);
%   % The same line as an angle on standard paper (signal in uV)
%   st_deg = ecg_wave_slope(ecg, 500, j, j + 40, kind='angle', mm_per_mv=10, ...
%                           mm_per_s=25, amplitude_per_mv=1000);
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/area.py (slope, slope_angle, angle_on_paper).
%
% Revision History:
%   2026: First release (ecg-diagnosis project); MATLAB port of the Python version.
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
    stop {mustBeNumeric}
    opts.kind (1,:) char = 'slope'
    opts.mm_per_mv {mustBeNumeric} = []
    opts.mm_per_s {mustBeNumeric} = []
    opts.amplitude_per_mv (1,1) {mustBeNumeric} = 1
end
kind = opts.kind;
if ~any(strcmp(kind, {'slope', 'angle'}))
    error('ecg_wave_slope:kind', 'kind must be one of slope, angle');
end
if strcmp(kind, 'angle') && (isempty(opts.mm_per_mv) || isempty(opts.mm_per_s))
    error('ecg_wave_slope:paper', ...
        'kind ''angle'' needs mm_per_mv (paper gain, mm/mV) and mm_per_s (paper speed, mm/s)');
end
fs = double(fs);
% Without a signal the rise and the run are given directly.
if isempty(ecg)
    if ~strcmp(kind, 'angle')
        error('ecg_wave_slope:ecg', 'ecg=None is only for kind ''angle'' (rise and run given)');
    end
    s = paper_angle(start, stop, opts.mm_per_mv, opts.mm_per_s, opts.amplitude_per_mv);
    return
end
x = double(ecg(:)).';
% NaN unless both points are given, distinct and inside the signal.
s = NaN;
if piecewise_missing(start) || piecewise_missing(stop)
    return
end
t0 = double(start);
t1 = double(stop);
% Coinciding points give no slope; for the angle the zero run is caught in paper_angle.
if strcmp(kind, 'slope') && t1 == t0
    return
end
if ~(piecewise_inside(x, t0) && piecewise_inside(x, t1))
    return
end
% The rise of the raw signal between the two points (no reference level).
rise = piecewise_sample(x, t1) - piecewise_sample(x, t0);
if strcmp(kind, 'slope')
    s = rise / ((t1 - t0) * 1000 / fs);
    return
end
s = paper_angle(rise, (t1 - t0) * 1000 / fs, opts.mm_per_mv, opts.mm_per_s, opts.amplitude_per_mv);
end

function deg = paper_angle(rise, run_ms, mm_per_mv, mm_per_s, amplitude_per_mv)
% paper_angle - Angle (deg, -90 to +90) on paper of a line rising rise (amplitude unit) over run_ms ms; NaN for a
% missing input or a zero run.
if piecewise_missing(rise) || piecewise_missing(run_ms) || run_ms == 0
    deg = NaN;
    return
end
% Rise and run in mm on paper: amplitude to mV to mm, ms to s to mm.
y_mm = double(rise) / amplitude_per_mv * mm_per_mv;
x_mm = double(run_ms) / 1000 * mm_per_s;
% A negative run (stop before start) uses atan, which keeps the angle in -90 to +90 as for a positive run.
if x_mm > 0
    deg = atan2(y_mm, x_mm) * (180 / pi);
else
    deg = atan(y_mm / x_mm) * (180 / pi);
end
end
