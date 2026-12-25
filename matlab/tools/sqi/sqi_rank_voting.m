function [ranking, score] = sqi_rank_voting(rankings)
% sqi_rank_voting - Channel ranking by voting between several channel rankings.
%
%   Each ranking lists the channel numbers from best to worst. The score of
%   a channel is its mean position over the rankings (1 = best), i.e. a Borda
%   count: the sum of its positions divided by the number of rankings (e.g.
%   the six rankings of sqi_rank_pseudo_periodicity, sqi_rank_rpeak_amplitude,
%   sqi_rank_non_gaussianity, sqi_rank_spectral_energy,
%   sqi_rank_power_variability and sqi_rank_periodicity). Channels are ranked
%   by increasing score, so a channel ranked well by most indexes comes first
%   even when one index ranks it poorly; equal scores keep the channel order.
%   Each ranking must be a permutation of 1 : channels.
%
% Syntax:
%   [ranking, score] = sqi_rank_voting(rankings)
%
% Inputs:
%   rankings: Matrix of channel rankings, one ranking per row (the 'ranking'
%       outputs of the sqi_rank_* functions, best first), number of rankings
%       x channels. Every row must be a permutation of 1 : channels
%       (integer values); otherwise the error sqi_rank_voting:notPermutation
%       (e.g. a 0-based Python ranking).
%
% Outputs:
%   ranking: Channel numbers ranked by the vote (best first; 1 x channels).
%   score: Mean position of the channels in the same order (1 x channels).
%
% Revision History:
%   2020: First release
%   2026: Renamed from VotingSQIs (snake_case); VotingSQIs remains as a
%       deprecated wrapper. The score is divided by the number of rankings
%       (it was divided by 6 whatever their number); the ranking is unchanged.
%   2026-12-24: A ranking that is not a complete permutation of 1 : channels
%       raises sqi_rank_voting:notPermutation (a 0-based Python ranking
%       made a channel absent); same check (0-based) in Python.
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

CH = size(rankings, 2);
% Every row a complete permutation of the 1-based channel numbers
if ~isnumeric(rankings) || ~ismatrix(rankings) || ~isequal(sort(double(rankings), 2), repmat(1 : CH, size(rankings, 1), 1))
    error('sqi_rank_voting:notPermutation', ...
        'Every ranking must be a permutation of the 1-based channel numbers 1 : %d (a 0-based Python ranking plus 1).', CH);
end
SQI = zeros(1, CH);
% Position of each channel in every ranking (the row index of the transposed rankings)
for ch = 1 : CH
    [r, ~] = find(rankings' == ch);
    SQI(ch) = sum(r)/size(rankings, 1); % mean position
end

% Ranking (ascending score)
[score, ranking] = sort(SQI);
end
