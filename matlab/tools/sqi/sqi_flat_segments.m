function [flat, starts] = sqi_flat_segments(x, fs, opts)
% sqi_flat_segments - Signal quality index: the windows of each channel in which the signal is flat (lead off, disconnected electrode, missing channel) or clipped at a constant value.
%
%   The record is cut into consecutive windows of window_ms, and a window is
%   flat when the peak-to-peak range (max - min) of the signal in it is at
%   most flat_range. A lead with an electrode attached carries the ECG, noise
%   and baseline drift, so it is never flat over a few hundred milliseconds
%   of the beat cycle; a lead whose electrode is off reads a constant (or, on
%   saturation, the rail value) on most machines. The window must be long
%   enough to span the isoelectric segments of a beat (e.g. 300 ms): the TP
%   segment of a slow rhythm can be flat on its own at the resolution of the
%   recorder.
%
% Syntax:
%   [flat, starts] = sqi_flat_segments(x, fs)
%   [flat, starts] = sqi_flat_segments(..., Name=Value)
%
% Inputs:
%   x: Channels x samples (unit u, e.g. uV), as recorded; a vector (any
%      orientation) is one channel.
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   window_ms: Window length (ms), at least 2 samples; consecutive, not
%      overlapping. A last window shorter than half a window is not a window
%      of its own: its samples join the previous window. Default: 300
%   flat_range: Largest peak-to-peak range of a flat window (unit u; the
%      default suits a signal in uV). Default: 10
%
% Outputs:
%   flat: Channels x windows logical, true where the window is flat. A
%      window that contains a NaN is not flat.
%   starts: 1 x windows, the 1-based first sample of each window.
%
% References:
%   G. D. Clifford, J. Behar, Q. Li, I. Rezek, Signal quality indices and data
%   fusion for determining clinical acceptability of electrocardiograms,
%   Physiological Measurement 2012;33(9):1419-1433,
%   doi:10.1088/0967-3334/33/9/1419 (flat-line and saturation checks of the
%   12-lead ECG).
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port with
%       the same help text and comments.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.window_ms (1,1) double = 300.0
    opts.flat_range (1,1) double = 10.0
end
window_ms = opts.window_ms;
flat_range = opts.flat_range;

x = double(x);
if isvector(x), x = x(:).'; end
[n_ch, n] = size(x);
% Consecutive windows of window_ms (at least 2 samples). A short tail of less than half a window is not a window
% of its own: it joins the last window, which then runs to the end of the signal.
w = max(2, np_round(window_ms * fs / 1000.0));
starts = 0 : w : n - 1; % 0-based here
if numel(starts) > 1 && n - starts(end) < w / 2
    starts = starts(1 : end-1);
end
nw = numel(starts);
flat = false(n_ch, nw);
for k = 1 : nw
    s0 = starts(k);
    if k == nw, e = n; else, e = s0 + w; end
    seg = x(:, s0 + 1 : e);
    % Flat: the peak-to-peak range in the window does not exceed flat_range (a constant or a clipped signal).
    % 'includenan' as numpy: a window with a NaN is not flat.
    flat(:, k) = (max(seg, [], 2, 'includenan') - min(seg, [], 2, 'includenan')) <= flat_range;
end
starts = starts + 1;
end
