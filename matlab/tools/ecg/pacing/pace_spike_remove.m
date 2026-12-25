function y = pace_spike_remove(x, spikes, fs, opts)
% pace_spike_remove - Removal of pacemaker stimuli (pace spikes) from a multichannel ECG before filtering and QRS detection.
%
%   The samples of each spike (from half_width_ms before to half_width_ms after
%   the spike sample, or its extent) are replaced in every channel by the
%   straight line between the samples just outside them. A spike is a broadband
%   impulse: left in the signal, a band-pass filter spreads it into a QRS-like
%   transient that misleads the QRS detector and the wave delineation. The GE
%   12SL program does the same: it 'remembers their height and position and
%   then removes them' before the QRS detector filters the data (GE 12SL
%   Physician's Guide, p. 22).
%
%   At the edge of the record the interpolation anchor is clipped to the
%   first or last sample, which is then kept as is (even when it belongs to
%   the spike); a spike that leaves no sample strictly between the two
%   anchors is left unchanged.
%
% Syntax:
%   y = pace_spike_remove(x, spikes, fs)
%   y = pace_spike_remove(..., Name=Value)
%
% Inputs:
%   x: Channels x samples (any unit; a vector is one channel).
%   spikes: 1-based sample indexes of the spikes, any orientation (e.g. from
%      pace_spike_detect).
%      Ignored when extent is given (the extent then sets the replaced samples).
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   half_width_ms: Samples within this distance (ms) of a spike (or
%      of its extent) are replaced; at least one sample on each side. Default: 4
%   extent: 2 x spikes, first and last 1-based sample of each spike
%      (pace_spike_detect); the replaced samples then run from half_width_ms
%      before the first to half_width_ms after the last, and spikes is not
%      used. Default: [] (the spike sample alone).
%
% Outputs:
%   y: Channels x samples, a copy of x with the spikes removed (units of x; a
%      vector input gives a 1 x samples row).
%
% References:
%   GE Healthcare, Marquette 12SL ECG Analysis Program, Physician's Guide,
%   2056246-002C (12SL v23, Rev C, 2019), p. 22 (PDF page index).
%
% Revision History:
%   2026: First release in Python (ecg-diagnosis project); MATLAB port,
%       kept in sync with the Python version.
%
% Authors:
%   Reza Sameni, 2026: Python version and MATLAB port
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    spikes {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.half_width_ms (1,1) double = 4.0
    opts.extent {mustBeNumeric} = []
end
half_width_ms = opts.half_width_ms;
extent = opts.extent;

y = double(x);
if isvector(y), y = y(:).'; end
n = size(y, 2);
% Half width in samples, at least one.
h = max(1, np_round(half_width_ms * fs / 1000.0));
spikes = spikes(:).';
if isempty(extent)
    ext = [spikes; spikes];
else
    ext = reshape(extent, 2, []);
end
% Each spike: the samples from h before its first to h after its last sample are replaced by the straight line
% between the samples just outside them (lo and hi, clipped to the record), in every channel.
for j = 1 : size(ext, 2)
    lo = max(ext(1, j) - h - 1, 1);
    hi = min(ext(2, j) + h + 1, n);
    % No sample lies strictly between lo and hi (a spike at the record's edge): nothing to replace.
    if hi - lo < 2
        continue
    end
    t = ((lo : hi) - lo) / (hi - lo);
    y(:, lo : hi) = y(:, lo) + (y(:, hi) - y(:, lo)) .* t;
end
end
