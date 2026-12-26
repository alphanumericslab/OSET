function y = smooth_reflect(x, fs, win_ms)
% smooth_reflect - Centered moving average over win_ms milliseconds, with reflected edges.
%
%   The beat is smoothed by a rectangular (boxcar) window of win_ms ms, used
%   to suppress residual noise before the shape tests of tools/ecg/morphology.
%   The window has an odd number of samples so that it is centered and does
%   not shift the waves; the edges are extended by reflection (without
%   repeating the edge sample) so that the output has the length of the
%   input and the ends are not pulled toward zero. A window of 0 or 1
%   sample, or a signal shorter than the window, is returned as is. The
%   window is summed and the sum divided once by its length, so that the
%   average of integer-valued samples (a recorded beat, a recording in
%   integer uV) is exact and a level that falls on a threshold is not decided
%   by round-off.
%
% Syntax:
%   y = smooth_reflect(x, fs, win_ms)
%
% Inputs:
%   x: Signal vector, any orientation
%   fs: Sampling frequency (Hz)
%   win_ms: Window length (ms)
%
% Outputs:
%   y: Smoothed signal, row vector of the length of x
%
% Revision History:
%   2026: MATLAB port of the Python version (smooth of _morphology_common,
%         ecg-diagnosis project), kept in sync with it
%   2026 (v5.1.0): The window is summed and divided once (every sample was
%         multiplied by 1/w first), so the average of integer-valued samples
%         is exact and equal in MATLAB and Python
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = double(x(:)).';
w = n_of(win_ms, fs);
% A window of at most one sample does not smooth.
if w <= 1
    y = x;
    return
end
% An odd width keeps the window centered on its sample.
if mod(w, 2) == 0
    w = w + 1;
end
h = floor(w/2);
n = numel(x);
% The reflection needs h samples beside each edge sample.
if n <= 2*h
    y = x;
    return
end
xp = [x(h + 1 : -1 : 2), x, x(n - 1 : -1 : n - h)]; % reflection of h samples at each edge
y = np_convolve(xp, ones(1, w), 'valid') / w; % sum first, one division: exact for integer samples
end
