function [values, ranking] = sqi_rank_non_gaussianity(x, standardize)
% sqi_rank_non_gaussianity - Channel ranking by non-Gaussianity: a negentropy approximation.
%
%   The index of each channel is Hyvarinen's negentropy approximation
%   J = k1*mean(x*exp(-x^2/2))^2 + k2*(mean(exp(-x^2/2)) - sqrt(1/2))^2,
%   k1 = 36/(8*sqrt(3) - 9), k2 = 24/(16*sqrt(3) - 27) (eq. 5.48 of the
%   reference; the 'Jb' method of sqi_negentropy). It is zero for Gaussian
%   data and grows with the non-Gaussianity of the amplitude distribution; a
%   source carrying the (fetal) ECG, with its sparse QRS complexes, is far
%   from Gaussian, while noise sources are close to Gaussian. Channels are
%   ranked by decreasing index (best first). The approximation assumes
%   zero-mean, unit-variance channels, so by default every channel is
%   standardized first (its mean removed and divided by its standard
%   deviation): the index and the ranking then do not depend on the
%   amplitude unit, the scale or the offset of each channel.
%
% Syntax:
%   [values, ranking] = sqi_rank_non_gaussianity(x)
%   [values, ranking] = sqi_rank_non_gaussianity(x, standardize)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit.
%   standardize (optional): true (default) standardizes every channel to
%       zero mean and unit variance (std with the N - 1 normalization)
%       before the index; a constant channel (zero standard deviation) gets
%       the index 0. false uses x as given (the behaviour before 2026, for
%       zero-mean, unit-variance channels such as the normalized components
%       of an ICA; otherwise the index changes with the scale of x).
%
% Outputs:
%   values: Index values (dimensionless) of the channels, sorted (best first;
%       1 x channels).
%   ranking: Channel numbers in the same order (1 x channels).
%
% References:
%   A. Hyvarinen, J. Karhunen, and E. Oja, Independent Component Analysis.
%   Wiley-Interscience, 2001, Chapter 5.
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI3 (snake_case); SQI3 remains as a deprecated
%       wrapper. The help text described the spectral energy ratio of
%       sqi_rank_spectral_energy.
%   2026: Every channel is standardized (zero mean, unit variance) before
%       the index, by default, so that the index and the ranking do not
%       depend on the amplitude unit or the scale of x (they did); optional
%       standardize (2nd input), false for the former behaviour (x used as
%       given). SQI3 keeps the former behaviour.
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(standardize)
    standardize = true;
end
if ~isscalar(standardize) || ~(islogical(standardize) || (isnumeric(standardize) && any(standardize == [0 1])))
    error('sqi_rank_non_gaussianity:standardize', 'standardize must be true or false');
end
[CH, ~] = size(x);
flat = false(1, CH);
if standardize
    % Zero mean and unit variance per channel: the approximation assumes them
    sd = std(x, 0, 2);
    flat = (sd == 0)';
    sd(sd == 0) = 1;
    x = (x - mean(x, 2)) ./ sd;
end
k1 = 36/(8*sqrt(3) - 9);
k2 = 24/(16*sqrt(3) - 27);
ind = zeros(1, CH);
% Negentropy approximation of each channel (both terms are nonnegative)
for ch = 1 : CH
    term1 = k1 * mean(x(ch, :).*exp(-(x(ch, :).^2)/2))^2;
    term2 = k2 * (mean(exp(-(x(ch, :).^2)/2)) - sqrt(2)/2)^2;
    ind(ch) = abs(term1 + term2);
end
ind(flat) = 0; % a constant channel carries no information

% Ranking (descending)
[values, ranking] = sort(ind, 'descend');
end
