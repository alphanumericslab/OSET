function ind = sqi_power_deviation(x, w)
% sqi_power_deviation - Signal quality index: deviation of the local power envelope of each
%   normalized channel.
%
%   Each channel is normalized (zero mean, unit variance) and its power
%   envelope is the square root of the moving average of x^2 over w samples
%   (a causal rectangular window). The index is the standard deviation of
%   this envelope, a measure of the nonstationarity of the channel power at
%   the scale of w. The ECG concentrates its energy in the QRS complexes.
%   For windows shorter than a beat (e.g. w = 0.2*fs), prominent QRS
%   complexes can produce large fluctuations of the RMS envelope and a large
%   index, whereas stationary noise gives a nearly constant envelope.
%   Transient artifacts can also increase this index, so a large value alone
%   does not identify a clean ECG.
%
% Syntax:
%   ind = sqi_power_deviation(x, w)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: each channel
%       is standardized first).
%   w: Power envelope window length (samples; rounded to an integer).
%
% Outputs:
%   ind: Index of each channel (channels x 1; dimensionless).
%
% Revision History:
%   2008: First release
%   2026: Renamed from ChannelIndex3 (snake_case); ChannelIndex3 remains as a
%       deprecated wrapper. Documented. The unused DFT bin and length inputs
%       removed (ChannelIndex3 still accepts and ignores them).
%   2026 (v5.1.0): Help: a large index is described as a property of the
%       envelope (QRS complexes or transient artifacts), not as a quality
%       criterion.
%
% Authors:
%   Reza Sameni, 2008
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Zero mean and unit variance per channel, so that the index compares envelope shapes, not gains
L2 = size(x, 2);
x = (x - mean(x, 2)*ones(1, L2)) ./ (std(x, [], 2)*ones(1, L2));
% Power envelope: square root of the moving average of x^2 over w samples
u = sqrt(filter(ones(1, round(w)), round(w), (x.^2)')');
ind = std(u, [], 2);
end
