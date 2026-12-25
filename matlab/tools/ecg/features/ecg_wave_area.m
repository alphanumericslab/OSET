function area = ecg_wave_area(ecg, fs, start, stop, opts)
% ecg_wave_area - Area between one ECG lead and a reference level over a window (amplitude unit x ms).
%
%   Integrates the signal minus a reference level (zero, a constant or a
%   line) between two sample positions and returns the signed (net) area,
%   the absolute area, or only its positive or negative part, in amplitude
%   unit x ms. Typical uses are the net QRS or T-wave area of an average beat
%   against its isoelectric level, e.g. for the QRS-T angle or the
%   ventricular gradient.
%
%   An absent wave (absent=true: the wave was looked for and is not there) has the area
%   absent_value (0); a bound or level that is NaN (not delineated, not measured) gives NaN:
%   nothing is guessed.
%
%   The signal is a straight line between samples, so the integration is exact: trapezoids,
%   split where the signal crosses the level. An Ashman unit is one small box of standard
%   paper (10 mm/mV, 25 mm/s): 1 mm x 1 mm = 0.1 mV x 40 ms = 4 uV s = 4000 uV ms.
%
%   Bounds are 1-based sample indexes, fractional where needed.
%
% Syntax:
%   area = ecg_wave_area(ecg, fs, start, stop)
%   area = ecg_wave_area(ecg, fs, start, stop, mode=..., ref=..., absent=..., absent_value=...)
%
% Inputs:
%   ecg: One lead (a vector of any orientation), e.g. an average beat.
%   fs: Sampling frequency (Hz).
%   start, stop: Sample indexes (1-based, may be fractional; NaN or [] = not delineated) of
%     the window (stop is the Python argument end).
%   Name-Value options:
%   mode: 'signed' (default): area above the level minus area below it; 'absolute': their
%     sum; 'positive': only the area above (>= 0); 'negative': only the area below (<= 0).
%   ref: Reference level: [] (the signal's zero, default), a constant, or the line
%     [v0, t0, slope] of ecg_reference_level(kind="line"). NaN = not measured.
%   absent: True when the wave is absent (looked for, not there): the result is
%     absent_value and the bounds are not read. Default false.
%   absent_value: The area of an absent wave. Default 0.
%
% Outputs:
%   area: Area in amplitude unit x ms; absent_value for an absent wave; NaN when a bound or
%     the level is NaN (not delineated), or the window lies outside the signal or is
%     reversed.
%   Errors: ecg_wave_area:mode for an unknown mode, ecg_wave_area:ref for a ref that is not
%   [], one number or three numbers.
%
% Example:
%   % Net and absolute area (uV x ms) of the QRS complex of an average beat (uV)
%   % against its isoelectric level
%   net = ecg_wave_area(beat, fs, qrs_on, qrs_off, ref=iso_level);
%   total = ecg_wave_area(beat, fs, qrs_on, qrs_off, mode='absolute', ref=iso_level);
%   net_ashman = net / 4000; % in Ashman units
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/area.py (area).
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
    stop {mustBeNumeric}
    opts.mode (1,:) char = 'signed'
    opts.ref {mustBeNumeric} = []
    opts.absent (1,1) logical = false
    opts.absent_value (1,1) {mustBeNumeric} = 0
end
modes = {'signed', 'absolute', 'positive', 'negative'};
if ~any(strcmp(opts.mode, modes))
    error('ecg_wave_area:mode', 'mode must be one of %s', strjoin(modes, ', '));
end
% An absent wave: its area is absent_value; the bounds are not read.
if opts.absent
    area = double(opts.absent_value);
    return
end
x = double(ecg(:)).';
lvl = piecewise_level(opts.ref, 'ecg_wave_area');
[ok, t0, t1] = piecewise_window(x, start, stop);
% A missing bound or level, or an unusable window: not measured.
if isempty(lvl) || ~ok
    area = NaN;
    return
end
[pos, neg] = integrate(x, t0, t1, lvl);
% neg is negative, so the absolute area is pos - neg.
switch opts.mode
    case 'signed'
        value = pos + neg;
    case 'absolute'
        value = pos - neg;
    case 'positive'
        value = pos;
    otherwise
        value = neg;
end
area = value * 1000 / double(fs); % unit x samples to unit x ms
end

function [pos, neg] = integrate(x, t0, t1, lvl)
% Exact integral of the piecewise-linear (signal - level) over [t0, t1], split by side: pos is the
% area above the level, neg the area below it (a negative number), both in amplitude unit x samples.
pos = 0;
neg = 0;
pts = piecewise_breakpoints(t0, t1);
d = zeros(1, numel(pts));
for i = 1 : numel(pts)
    d(i) = piecewise_sample(x, pts(i)) - piecewise_level_at(lvl, pts(i));
end
for i = 1 : numel(pts) - 1
    dt = pts(i + 1) - pts(i);
    a = d(i);
    b = d(i + 1);
    % A step on one side of the level (or touching it): one trapezoid, booked to the side of its sign.
    if a * b >= 0
        part = (a + b) / 2 * dt;
        if a + b >= 0
            pos = pos + part;
        else
            neg = neg + part;
        end
    else % the signal crosses the level inside this step
        % Two triangles, before and after the crossing xc (samples from the step start).
        xc = dt * a / (a - b);
        first = a / 2 * xc;
        second = b / 2 * (dt - xc);
        pos = pos + py_max(first, second);
        neg = neg + py_min(first, second);
    end
end
end

function m = py_max(a, b)
% The larger of a and b: a unless b is larger, as Python's max (a NaN in a is kept, unlike MATLAB's max).
if b > a
    m = b;
else
    m = a;
end
end

function m = py_min(a, b)
% The smaller of a and b: a unless b is smaller, as Python's min.
if b < a
    m = b;
else
    m = a;
end
end
