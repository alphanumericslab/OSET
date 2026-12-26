function [Tr_sig, loc] = sig_trend(sig)
% sig_trend - Signal trend from the midpoints of successive local maxima and minima.
%
%   Finds the local maxima and the local minima of the signal (findpeaks on
%   sig and -sig) and pairs the k-th maximum with the k-th minimum (k = 1,
%   ..., the smaller of the two counts). The trend is the midpoint
%   (maximum + minimum)/2 of each pair, i.e. the center line of the
%   oscillation envelope, sampled once per cycle at the location of the
%   minimum. Since strict local maxima and minima alternate, the pairs are
%   adjacent extrema; for an oscillatory signal riding on a slow drift (e.g.
%   an EMG envelope or a respiration-modulated signal) the midpoints follow
%   the drift and cancel the oscillation.
%
% Syntax:
%   [Tr_sig, loc] = sig_trend(sig)
%
% Inputs:
%   sig: Input signal (vector, at least three samples; any amplitude unit).
%
% Outputs:
%   Tr_sig: Trend values, one per (maximum, minimum) pair (units of sig).
%   loc: Sample indices (1-based) of the local minima of the pairs, where
%       the trend values are placed, e.g. plot(loc, Tr_sig).
%
% Requirements:
%   Signal Processing Toolbox (findpeaks)
%
% Notes:
%   The record endpoints are not extrema (findpeaks), and an extra maximum
%   or minimum at the end of the record is dropped.
%
% Example:
%   % Trend of a slowly drifting oscillation
%   t = 0 : 0.001 : 10; sig = sin(2*pi*5*t) + 0.2*t;
%   [Tr_sig, loc] = sig_trend(sig);
%   plot(t, sig, t(loc), Tr_sig, 'o-');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: help rewritten; the code is
%      unchanged; Python port. Details under Revision History.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox).
%   2026: Included in OSET.
%   2026 (v5.1.0): At least three samples are required (the help said two; a
%       two-sample input stopped inside findpeaks): explicit error
%       sig_trend:length.
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Input check: a single signal vector
if nargin ~= 1
    error('***wrong number of input arguments. Refer to Manual for details***')
else
    if isscalar(sig)
        error('***input has to be a double vector or matrix***')
    end
end
% A local extremum needs a sample on each side
if numel(sig) < 3
    error('sig_trend:length', 'sig_trend: sig must have at least three samples');
end

% Local maxima and minima, paired in order (adjacent extrema alternate)
[maxima, ~] = findpeaks(sig);
[~, loc_minima] = findpeaks(-sig);
minima = sig(loc_minima);
m = min(length(maxima), length(minima));
maxima = maxima(1:m);
minima = minima(1:m);
loc_minima = loc_minima(1:m);
Tr_sig = (maxima + minima)/2; % midpoint of each max/min pair
loc = loc_minima; % the trend is placed at the minima

end
