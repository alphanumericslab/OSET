function v = level_at(x, i, fs, half_ms)
% level_at - Reference level at sample i: the sample itself, or the mean over +-half_ms around it.
%
%   Used for the isoelectric reference of a wave (the level at QRS onset in qrs_wave_segments).
%   Averaging over a short window around the fiducial point reduces the effect of noise on a single
%   sample; the window is clipped at the ends of the signal, so it is one-sided there.
%
% Syntax:
%   v = level_at(x, i, fs, half_ms)
%
% Inputs:
%   x: signal vector (uV)
%   i: sample index (1-based; rounded and clipped into the signal by as_index); a missing
%       point (NaN or []) gives NaN
%   fs: sampling frequency (Hz)
%   half_ms: half-width of the averaging window (ms); default 0: the sample alone (the
%       half-width in samples is round(half_ms*fs/1000))
%
% Outputs:
%   v: the level (uV)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with the
%       reviewed Python version
%   2026: A missing point gives NaN (it gave the mean of the whole signal)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(half_ms)
    half_ms = 0;
end
n = numel(x);
i = as_index(i, n);
if isnan(i) % missing point
    v = NaN;
    return
end
h = n_of(half_ms, fs);
v = mean(x(max(i - h, 1) : min(i + h, n))); % both ends clipped into the signal
end
