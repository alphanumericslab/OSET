function y = smooth_reflect(x, fs, win_ms)
% smooth_reflect - Centred moving average over win_ms milliseconds, with reflected edges.
%
%   The beat is smoothed by a rectangular (boxcar) window of win_ms ms, used
%   to suppress residual noise before the shape tests of tools/ecg/morphology.
%   The window has an odd number of samples so that it is centred and does
%   not shift the waves; the edges are extended by reflection (without
%   repeating the edge sample) so that the output has the length of the
%   input and the ends are not pulled towards zero. A window of 0 or 1
%   sample, or a signal shorter than the window, is returned as is.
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
% An odd width keeps the window centred on its sample.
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
y = np_convolve(xp, ones(1, w)/w, 'valid');
end
