function [counts, starts] = sqi_stroke_count(x, fs, opts)
% sqi_stroke_count - Signal quality index: number of up and down strokes larger than a given
%   amplitude in consecutive windows of each channel (muscle artifact).
%
%   A stroke is a monotone excursion of the signal between two turning points
%   whose height exceeds min_stroke (a turning point is accepted only once the
%   signal has moved back from it by more than min_stroke: a hysteresis zig-zag,
%   so that small ripples do not split a stroke). Strokes are counted in
%   consecutive windows of window_s; a stroke belongs to the window in which
%   it ends, and the stroke still in progress at the end of the signal is
%   not counted. Muscle tremor gives many fast strokes; the waves of a beat
%   give a few. The Philips DXL algorithm calls artifact present 'when more
%   than 16 up-and-down strokes exceeding 1mm in amplitude are detected
%   within 1 second' (1 mm = 100 uV at standard gain).
%
% Syntax:
%   [counts, starts] = sqi_stroke_count(x, fs)
%   [counts, starts] = sqi_stroke_count(..., Name=Value)
%
% Inputs:
%   x: Channels x samples (same unit as min_stroke, e.g. uV; a vector is one
%      channel).
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   min_stroke: Smallest stroke height. Default: 100 (uV: 1 mm at 10 mm/mV)
%   window_s: Window length (s); a last window shorter than half a
%      window is dropped (its strokes count in the previous window). Default: 1
%
% Outputs:
%   counts: Channels x windows, the number of strokes ending in each window.
%   starts: 1 x windows, the 1-based first sample of each window.
%
% References:
%   Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J
%   (PH110C), 12/2025, Table 6-11 (Morphology Lead Measurements), parameter
%   AFACT, p. 104 of the PDF.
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
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.min_stroke (1,1) double = 100.0
    opts.window_s (1,1) double = 1.0
end
min_stroke = opts.min_stroke;
window_s = opts.window_s;

x = double(x);
if isvector(x), x = x(:).'; end
[n_ch, n] = size(x);
% Consecutive windows of window_s. A short tail of less than half a window is not a window of its own: it joins
% the last window.
w = max(1, np_round(window_s * fs)); % at least one sample: the colon needs a nonzero step
starts = 0 : w : n - 1; % 0-based here
if numel(starts) > 1 && n - starts(end) < w / 2
    starts = starts(1 : end-1);
end
nw = numel(starts);
counts = zeros(n_ch, nw);
for c = 1 : n_ch
    ends = strokes_end(x(c, :), min_stroke); % 1-based
    % A stroke counts in the window holding its end sample; ends in a merged tail go to the last window.
    if ~isempty(ends)
        k = min(floor((ends - 1) / w), nw - 1) + 1;
        counts(c, :) = counts(c, :) + accumarray(k(:), 1, [nw, 1]).';
    end
end
starts = starts + 1;
end

function ends = strokes_end(v, h)
% Hysteresis zig-zag of one channel v: the 1-based samples of the turning points that end a stroke of
% height > h. A running extremum is followed in the current direction; it is confirmed as a turning
% point once the signal has moved back from it by more than h, which starts the next stroke.
ends = zeros(1, 0);
if numel(v) < 2
    return
end
% Until the first stroke is found the direction is unknown: track the running maximum and minimum.
lo_i = 1; hi_i = 1;
direction = 0; % +1 rising, -1 falling, 0 not yet known
ext_i = 1;
for i = 2 : numel(v)
    s = v(i);
    if direction == 0
        if s > v(hi_i), hi_i = i; end
        if s < v(lo_i), lo_i = i; end
        if v(hi_i) - v(lo_i) > h % the first stroke: from the earlier extreme to the later one
            if hi_i > lo_i, direction = 1; ext_i = hi_i; else, direction = -1; ext_i = lo_i; end
        end
    elseif direction == 1
        % Rising: follow the maximum; a fall of more than h below it ends the stroke at the maximum.
        if s > v(ext_i)
            ext_i = i;
        elseif v(ext_i) - s > h
            ends(end + 1) = ext_i; %#ok<AGROW>
            direction = -1; ext_i = i;
        end
    else
        % Falling: follow the minimum; a rise of more than h above it ends the stroke at the minimum.
        if s < v(ext_i)
            ext_i = i;
        elseif s - v(ext_i) > h
            ends(end + 1) = ext_i; %#ok<AGROW>
            direction = 1; ext_i = i;
        end
    end
end
end
