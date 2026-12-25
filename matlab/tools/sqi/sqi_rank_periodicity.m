function [values, ranking] = sqi_rank_periodicity(x, peaks)
% sqi_rank_periodicity - Channel ranking by periodicity: the periodic component analysis (PiCA) measure.
%
%   The periodicity measure of periodic component analysis (Sameni et al.
%   2008) on a single channel: the correlation of the signal with itself
%   one beat later, at the same cardiac phase, normalized by its power,
%     ind = mean(x(T0) .* x(T1)) / mean(x.^2),
%   where (T0, T1) are the sample pairs of equal cardiac phase of
%   consecutive beats (synchronous_phase_samples, from the R-peaks of the
%   channel). The samples before the first R-peak have no previous beat and
%   are paired with the samples one mean RR interval later. A channel whose
%   beats repeat closely (a clean ECG or fetal ECG component) scores near 1;
%   noise scores near 0. Channels are ranked by decreasing index, e.g. to
%   select the fetal components of a source separation of abdominal
%   recordings. A channel with a NaN index (e.g. an all-zero channel, 0/0)
%   is ranked last.
%
% Syntax:
%   [values, ranking] = sqi_rank_periodicity(x, peaks)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit
%      (the index is a dimensionless ratio).
%   peaks: Cell array with the R-peak impulse train of each channel (1 x
%      samples, ones at the R-peaks, zeros elsewhere).
%
% Outputs:
%   values: Index values of the channels (dimensionless), sorted (best
%      first; NaN last).
%   ranking: Channel numbers in the same order (best first).
%
% References:
%   R. Sameni, C. Jutten, M. B. Shamsollahi, Multichannel electrocardiogram
%   decomposition using periodic component analysis, IEEE Transactions on
%   Biomedical Engineering 2008;55(8):1935-1940, doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI6 (snake_case); SQI6 remains as a deprecated
%       wrapper. Calls synchronous_phase_samples (formerly SynchPhaseTimes2).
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
ind = zeros(1, CH);
for ch = 1 : CH
    % Mean RR interval (samples) and the sample pairs of equal phase in consecutive beats
    T = mean(diff(find(peaks{ch})));
    [T0, T1] = synchronous_phase_samples(peaks{ch});
    % The samples before the first pair have no previous beat: pair them with
    % the samples one mean RR interval later
    be4peak = 1 : T0(1) - 1;
    T0 = [be4peak T0];
    T1 = [be4peak + round(T) T1];
    % One-beat-lag correlation normalized by the power (near 1 for repeating beats)
    ind(ch) = mean(x(ch, T0).*x(ch, T1)) / mean(x(ch, :).^2);
end

% Ranking (descending; a NaN index, e.g. of a dead channel, is ranked last)
[values, ranking] = sort(ind, 'descend', 'MissingPlacement', 'last');
end
