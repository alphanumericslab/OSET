function [ind, rank] = ECGChannelRanking(x, fs)
% ECGChannelRanking - Deprecated: use sqi_rank_channels instead.
%
%   Calls sqi_rank_channels with the indexes and weights of the 2008 code,
%   without ChannelIndex6 (merged into ChannelIndex8; it was never computed
%   and returned zeros):
%     rank0: saturation test (ChannelIndex0, now sqi_level_crossing): the
%         percentage of samples between 0.95 max and max plus the percentage
%         between min and 0.95 min of each channel; hard threshold: a channel
%         above 30% gets the worst rank (0.95 and 30 are the legacy values);
%     rank1: sqi_fetal_band_energy(x) (formerly ChannelIndex1), higher is
%         better;
%     rank2: sqi_power_fluctuation(x, 0.2 fs) (formerly ChannelIndex2),
%         higher is better;
%     rank3: sqi_power_fluctuation(x, 3 fs), lower is better (legacy:
%         decreasing order of 1./index);
%     rank4: sqi_negentropy(x) (formerly ChannelIndex4), higher is better;
%     rank5: sqi_zero_crossing(x) (formerly ChannelIndex5), lower is better
%         (legacy: decreasing order of 1./index);
%   with the score
%     ((rank0-1) + 2*(rank1-1) + (rank2-1) + 0.5*(rank3-1) + 0.5*(rank4-1)
%         + 0.5*(rank5-1))/5.5
%   (the legacy formula without its term 2*(rank6-1); the divisor is the sum
%   of the remaining weights, 5.5 instead of 7.5).
%
%   The output differs from the 2008 code by design: that code returned
%   ind = ChannelIndex6 (always zero) and rank = rank6 - 1, i.e. it ranked by
%   ChannelIndex6 only, the weighted vote being commented out. Another
%   difference: a NaN index (e.g. a flat channel) is now ranked last; the
%   legacy decreasing sort ranked it first.
%
% Syntax:
%   [ind, rank] = ECGChannelRanking(x, fs)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit.
%   fs: Sampling frequency (Hz).
%
% Outputs:
%   ind: Score of each channel (channels x 1, from 0 for the best possible
%       channel to channels - 1): the 'score' output of sqi_rank_channels.
%   rank: Channel numbers from best to worst (channels x 1): the 'ranking'
%       output of sqi_rank_channels.
%
% Revision History:
%   2008: First release
%   2026: Deprecated; calls sqi_rank_channels with the legacy indexes and
%       weights without ChannelIndex6
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGChannelRanking has been deprecated. Use sqi_rank_channels instead.');

sqis = struct( ...
    'name', {@saturation_percentage, 'sqi_fetal_band_energy', 'sqi_power_fluctuation', ...
        'sqi_power_fluctuation', 'sqi_negentropy', 'sqi_zero_crossing'}, ...
    'args', {{}, {1000}, {.2*fs}, {3*fs}, {}, {}}, ... % fetal band: fs = 1000, the legacy filtering at the rate of x
    'weight', {1, 2, 1, 0.5, 0.5, 0.5}, ...
    'better', {'', 'higher', 'higher', 'lower', 'higher', 'lower'}, ...
    'threshold', {30, [], [], [], [], []}, ... % legacy hard threshold of the saturation test (percent)
    'threshold_side', {'above', '', '', '', '', ''});
[rank, ind] = sqi_rank_channels(x, sqis);
end

function ind0 = saturation_percentage(x)
% Legacy saturation test: percentage of samples between 0.95 max and max (upwards saturation)
% plus between min and 0.95 min (downwards saturation); 0.95 is the legacy value
ind0 = sqi_level_crossing(x, .95*max(x, [], 2), max(x, [], 2)) ...
    + sqi_level_crossing(x, min(x, [], 2), .95*min(x, [], 2));
end
