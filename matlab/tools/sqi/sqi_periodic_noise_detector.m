function [ind, xcore] = sqi_periodic_noise_detector(x, fs, f0)
% sqi_periodic_noise_detector - Signal quality index: detection of channels saturated or modulated by a periodic (sine or square wave) interference.
%
%   A channel dominated by a periodic interference (a sine or square wave,
%   or a saturation that toggles periodically) has an autocorrelation with
%   peaks at exactly regular lags, whereas the ECG (whose RR intervals vary)
%   and broadband noise give less regularly spaced peaks. For each channel, the
%   unbiased autocorrelation (xcorr divided by the number of overlapping
%   samples at each lag) is computed, its positive peaks are detected
%   (peak_det_local_search at the rate f0) over the central lags, from about
%   -T/2 to +T/2 for T samples (where enough samples overlap for a reliable
%   estimate), and the index is the standard deviation of the spacing of
%   these peaks in seconds. The smaller the index, the more regular the peaks
%   and the more likely the channel is corrupted by periodic noise (0.05 s is an
%   example of a threshold, not a validated value: set it for your data). A
%   small index needs enough peaks to mean anything: with no spacing (fewer than
%   two peaks) the function returns NaN, and with one spacing (two peaks) it
%   returns zero by convention, although a single spacing cannot establish
%   regularity.
%
% Syntax:
%   [ind, xcore] = sqi_periodic_noise_detector(x, fs, f0)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: ind does
%      not depend on it).
%   fs: Sampling frequency (Hz).
%   f0: Approximate frequency of the periodic interference (Hz), e.g. 4.
%
% Outputs:
%   ind: Index of each channel (channels x 1, seconds); NaN with fewer than
%      two peaks (no spacing) and 0 with two peaks (one spacing, by
%      convention: one spacing cannot establish regularity).
%   xcore: Unbiased autocorrelation of each channel (squared units of x; channels x
%      (2*samples - 1), lags -(samples - 1) to samples - 1).
%
% Revision History:
%   2013: First release
%   2026: Renamed from ChannelIndex11 (snake_case); ChannelIndex11 remains as
%       a deprecated wrapper. Calls peak_det_local_search (formerly PeakDetection).
%   2026 (v5.1.0): Help: the returned value with no spacing (NaN) and with one
%       spacing (0 by convention) is stated; 0.05 s is an example of a
%       threshold.
%
% Authors:
%   Reza Sameni, 2013
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

L1 = size(x, 1);
L2 = size(x, 2);
ind = zeros(L1, 1);
xcore = zeros(L1, 2*L2 - 1);
for i = 1 : L1
    % Unbiased autocorrelation: each lag divided by its number of overlapping samples
    xcore(i, :) = xcorr(x(i, :)) ./ [1 : L2, L2 - 1 : -1 : 1];
    px = peak_det_local_search(xcore(i, :), f0/fs, 1); % positive peaks
    % Peaks over the central lags (about -L2/2 to L2/2), where enough samples
    % overlap for a reliable estimate
    ix = find(px(round(L2/2) : round(3*L2/2)));
    % Irregularity of the peak spacing (s): near zero for a periodic interference
    ind(i) = std(diff(ix))/fs;
end
end
