function d = line_db(x, fs, f0)
% line_db - Power at f0 above the median power of the bins 2-6 Hz away (dB),
%   on the Welch spectrum averaged over channels, for ecg_prefilter_diagnostic.
%
%   The spectrum is scipy.signal.welch with its defaults (scipy_welch): periodic
%   Hann window of at most 4 s, 50 % overlap, constant detrend of each segment,
%   one-sided density.
%
%   The line power is the largest of the bin nearest f0 and its two
%   neighbours (f0 may fall between bins); the background is the median of
%   the bins 2 to 6 Hz away on either side, which excludes the line's own
%   leakage and is robust to other narrow peaks.
%
% Syntax:
%   d = line_db(x, fs, f0)
%
% Inputs:
%   x: Signal, channels x samples.
%   fs: Sampling frequency (Hz).
%   f0: The line frequency (Hz).
%
% Outputs:
%   d: The line's prominence (dB), -Inf when no neighbouring bin exists or
%       the power at f0 is not positive.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Welch spectrum averaged over channels; segments of at most 4 s (0.25 Hz bins).
N = size(x, 2);
nper = floor(min(N, 4 * fs) + 1e-9);   % samples: at most 4 s
[f, P] = scipy_welch(x, fs, nper);
nf = numel(f);
p = mean(P, 1);
% The line's power: the largest of the bin nearest f0 and its two neighbours (f0 may fall between bins); the
% background: the median of the bins 2 to 6 Hz away on either side.
[~, k] = min(abs(f - f0));
near = abs(f - f0) >= 2 & abs(f - f0) <= 6;
% No background bins, or no power at the line: no line.
if ~any(near) || p(k) <= 0
    d = -inf;
    return
end
d = 10 * log10(max(p(max(1, k - 1) : min(nf, k + 1))) / max(median(p(near)), 1e-30)); % no division by zero
end
