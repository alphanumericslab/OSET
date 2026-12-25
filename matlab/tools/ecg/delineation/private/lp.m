function y = lp(x, fs, fc, pad_periods)
% lp - Zero-phase second-order Butterworth low-pass filter (scipy sosfiltfilt rules)
%
%   Each row of x is filtered at the cut-off fc forward and backward, which keeps the
%   waves in place (no phase shift of the boundaries). The signal is padded (odd
%   extension) by pad_periods periods of the cut-off (floor(fs / fc) samples each), at
%   most the row length less one sample, so the filter's edge transients are reduced
%   at the ends of the beat; the steady-state initial conditions are scaled by the
%   first sample (scipy.signal.sosfiltfilt with padtype 'odd', on the sections of
%   scipy.signal.butter(2, fc / (fs / 2), output='sos'); see scipy_butter_sos and
%   scipy_sosfiltfilt). x is returned unchanged when fc is empty or at or above
%   fs / 2.
%
% Syntax:
%   y = lp(x, fs, fc)
%   y = lp(x, fs, fc, pad_periods)
%
% Inputs:
%   x: Channels x samples signal
%   fs: Sampling frequency (Hz)
%   fc: Cut-off frequency (Hz), or [] (no filtering)
%   pad_periods: Number of cut-off periods of padding (default 3)
%
% Outputs:
%   y: Channels x samples filtered signal
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4, pad_periods = 3; end
% No low-pass to apply: a cut-off at or above Nyquist leaves the signal unchanged.
if isempty(fc) || fc >= fs / 2
    y = x;
    return
end
% Second-order sections, run forward and backward; the pad length is whole periods of the cut-off in samples
% (1e-9 keeps an exact ratio fs / fc from rounding down).
sos = scipy_butter_sos(2, fc / (fs / 2), 'lowpass');
y = scipy_sosfiltfilt(sos, x, min(size(x, 2) - 1, pad_periods * floor(fs / fc + 1e-9)));
end
