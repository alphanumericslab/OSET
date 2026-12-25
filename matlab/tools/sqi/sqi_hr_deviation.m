function ind = sqi_hr_deviation(x, ff, fs, th)
% sqi_hr_deviation - Signal quality index: deviation of the heart rate of the detected peaks from the
%   expected heart rate.
%
%   Positive and negative R peaks are both accepted by working on |x|. The
%   local maxima of |x| within a search window of about one expected beat
%   period (peak_det_simple with the rate ff) are kept when they exceed th
%   times the channel maximum; their mean instantaneous rate, the mean of
%   fs/RR over the RR intervals, is compared with ff. The index is the
%   absolute difference: a channel whose dominant peaks follow the expected
%   heart rate scores near 0, while noise, missed or extra beats move it away.
%   Smaller values indicate better channels. A channel with fewer than two
%   peaks above the threshold has the index NaN.
%
% Syntax:
%   ind = sqi_hr_deviation(x, ff, fs, th)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   ff: Expected heart rate (Hz).
%   fs: Sampling frequency (Hz).
%   th: Amplitude threshold of the peaks, relative to the channel maximum (0 to 1).
%
% Outputs:
%   ind: Index of each channel (channels x 1, Hz).
%
% Revision History:
%   2008: First release
%   2026: Renamed from ChannelIndex8 (snake_case); ChannelIndex8 remains as a
%       deprecated wrapper. Calls peak_det_simple directly (the deprecated
%       PeakDetection5 called it with the same arguments).
%
% Authors:
%   Reza Sameni, 2008
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

L1 = size(x, 1);
x = abs(x); % positive and negative peaks
ind = zeros(L1, 1);
for i = 1 : L1
    MAX = max(x(i, :));
    % Local maxima of |x| about one beat apart, kept only above the amplitude threshold
    peaks = peak_det_simple(x(i, :), ff/fs, 1, 0);
    I = find(peaks & x(i, :) > th*MAX);
    % Mean instantaneous heart rate (Hz) against the expected rate
    HR = mean(fs ./ diff(I));
    ind(i) = abs(HR - ff);
end
end
