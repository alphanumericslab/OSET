function k = n_of(ms, fs)
% n_of - Number of samples in ms milliseconds at fs Hz (rounded, at least 0).
%
%   The rounding is numpy's (ties to even, np_round), as in the Python reference, so that both
%   languages cut the same windows; fs need not be an integer.
%
% Syntax:
%   k = n_of(ms, fs)
%
% Inputs:
%   ms: duration (ms)
%   fs: sampling frequency (Hz), any positive real
%
% Outputs:
%   k: number of samples
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, _morphology_common.n_of)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

k = max(np_round(double(ms) * fs / 1000.0), 0);
end
