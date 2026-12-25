function [values, ranking] = sqi_rank_spectral_energy(x, fs)
% sqi_rank_spectral_energy - Channel ranking by the energy ratio in the 1-70 Hz band.
%
%   Most of the energy of the ECG lies between about 1 and 70 Hz, while
%   baseline wander lies below and muscle noise and high-frequency
%   interference largely above. Each channel is filtered (zero-phase,
%   filtfilt) by a Chebyshev type II bandpass filter (pass band 1-70 Hz,
%   stop bands below 0.5 Hz and above 71 Hz, 1 dB pass-band ripple, 150 dB
%   stop-band attenuation, the minimum order from cheb2ord, applied as
%   second-order sections), and the index is the ratio of the output and
%   input powers, the share of the channel power in the ECG band. Channels
%   are ranked by decreasing index; a channel with a NaN index (e.g. an
%   all-zero channel, 0/0) is ranked last.
%
% Syntax:
%   [values, ranking] = sqi_rank_spectral_energy(x, fs)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit
%      (the index is a dimensionless power ratio).
%   fs: Sampling frequency (Hz), above 142 Hz (the upper stop-band edge,
%      71 Hz, must be below fs/2).
%
% Outputs:
%   values: Index values of the channels (dimensionless), sorted (best
%      first; NaN last).
%   ranking: Channel numbers in the same order (best first).
%
% Requirements:
%   Signal Processing Toolbox (cheb2ord, cheby2, zp2sos, filtfilt)
%
% Notes:
%   The narrow transition bands and the 150 dB attenuation give a very high
%   filter order (e.g. 108 at 1 kHz). Its poles computed by MATLAB and by
%   SciPy (Python version) differ by up to about 1e-3, and the power ratios
%   by up to about 1%: channels with nearly equal indexes can swap in the
%   ranking.
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI4 (snake_case); SQI4 remains as a deprecated
%       wrapper.
%   2026: Channels with a NaN index (e.g. an all-zero channel, 0/0) are
%       ranked last (MATLAB sort 'descend' ranked them first)
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: help and comments
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[CH, ~] = size(x);
% Chebyshev type II bandpass of the ECG band, at the minimum order meeting
% the specification (flat pass band, equiripple stop bands)
Fn = fs/2;                          % Nyquist frequency (Hz)
Wp = [1.0 70]/Fn;                   % pass band (normalized)
Ws = [0.5 71]/Fn;                   % stop band (normalized)
Rp = 1;                             % pass band ripple (dB)
Rs = 150;                           % stop band attenuation (dB)
[n, Ws] = cheb2ord(Wp, Ws, Rp, Rs);
[z, p, k] = cheby2(n, Rs, Ws);
[sosbp, gbp] = zp2sos(z, p, k);     % second-order sections: numerically robust at this high order
ind = zeros(1, CH);
for ch = 1 : CH
    % Share of the channel power in the band (zero-phase filtering)
    yk = filtfilt(sosbp, gbp, x(ch, :));
    ind(ch) = mean(yk.^2)/mean(x(ch, :).^2);
end

% Ranking (descending; a NaN index, e.g. of a dead channel, is ranked last)
[values, ranking] = sort(ind, 'descend', 'MissingPlacement', 'last');
end
