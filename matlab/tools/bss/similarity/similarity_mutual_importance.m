function importance = similarity_mutual_importance(x1, x2, mode, kappa)
% similarity_mutual_importance - Joint importance of the channel pairs of two signals, from the channel variances.
%
%   The importance of the pair (i, j) is the product of the fraction of the
%   total variance of x1 carried by its channel i and the fraction of the
%   total variance of x2 carried by its channel j. It weights a waveform
%   similarity (similarity_autocorr_spectral, similarity_sync_avg_cov) when
%   the components of two source separation runs are matched, so that a
%   match between two weak components counts less than a match between two
%   strong ones.
%
% Syntax:
%   importance = similarity_mutual_importance(x1, x2)
%   importance = similarity_mutual_importance(x1, x2, mode, kappa)
%
% Inputs:
%   x1, x2: Multichannel signals (N1 x T1 and N2 x T2 samples), each in
%       units for which the variance is meaningful and common to its
%       channels: e.g. source components back-projected to the sensors, or
%       scaled by the norms of their mixing vectors (components normalized
%       to unit variance are all equally important). A vector (row or
%       column) is one channel.
%   mode (optional): 'linear-scale' (default): the product of the variance
%       fractions, m(i, j); the entries sum to 1. 'exp-scale':
%       exp(-(1 - m) / (kappa (1 - median(m)))), rescaled to the range
%       [0, 1], which contrasts the pairs above the median with those below
%       it. Case-insensitive.
%   kappa (optional): Scale of the exponential map (unitless, > 0); used by
%       'exp-scale' only. Default 1.
%
% Outputs:
%   importance: Mutual importance (N1 x N2; unitless, in [0, 1]). With
%       'exp-scale', all ones when all the pairs are equally important.
%
% Notes:
%   - Errors: 'similarity_mutual_importance:mode',
%     'similarity_mutual_importance:kappa' (not positive),
%     'similarity_mutual_importance:length' (a single sample),
%     'similarity_mutual_importance:constant' (all the channels of a signal
%     are constant).
%   - The Python similarity_mutual_importance gives the same results.
%
% Example:
%   x = [3, -3, 3, -3; 1, -1, 1, -1];
%   similarity_mutual_importance(x, x)   % [0.81 0.09; 0.09 0.01]
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(mode), mode = 'linear-scale'; end
if nargin < 4 || isempty(kappa), kappa = 1; end
mode = lower(char(mode));
if ~any(strcmp(mode, {'linear-scale', 'exp-scale'}))
    error('similarity_mutual_importance:mode', 'mode must be ''linear-scale'' or ''exp-scale''.');
end
if ~(kappa > 0)
    error('similarity_mutual_importance:kappa', 'kappa must be positive.');
end

% Product of the power fractions: large only if both channels are strong
m = fractions(x1) * fractions(x2)';
if strcmp(mode, 'linear-scale')
    importance = m;
    return
end

% Exponential contrast around the median pair, then the full range [0, 1]
med = median(m(:));
if med == 1
    importance = ones(size(m)); % a single pair
    return
end
m = exp(-(1 - m) / (kappa * (1 - med)));
span = max(m(:)) - min(m(:));
if span > 0
    importance = (m - min(m(:))) / span;
else
    importance = ones(size(m)); % all pairs equal
end
end

function f = fractions(x)
x = double(x);
if isvector(x)
    x = x(:)'; % a vector is one channel
end
if size(x, 2) < 2
    error('similarity_mutual_importance:length', 'The signals must have at least two samples.');
end
v = var(x, 0, 2); % power of each channel
if ~(sum(v) > 0)
    error('similarity_mutual_importance:constant', ...
        'All the channels of a signal are constant: the variance fractions are undefined.');
end
f = v / sum(v);
end
