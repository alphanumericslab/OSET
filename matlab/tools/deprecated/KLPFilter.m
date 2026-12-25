function [lowpassed,a] = KLPFilter(y, fc, varargin)
% KLPFilter - Deprecated: use lp_filter_kalman instead.
%
%   KLPFilter(y, fc, VarWinlen, VarWinlen1, gamma) keeps the legacy
%   defaults of the windows: 1/10 of the signal length.
%
% Revision History:
%   2026: Passes the legacy default windows (round(size(y, 2)/10) samples)
%       that lp_filter_kalman requires (r_adapt_wlen, innov_wlen).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('KLPFilter has been deprecated. Use lp_filter_kalman instead.');
for k = numel(varargin) + 1 : 2
    varargin{k} = [];
end
for k = 1 : 2
    if isempty(varargin{k})
        varargin{k} = round(size(y, 2)/10); % legacy default: 1/10 of the signal length
    end
end
[lowpassed,a] = lp_filter_kalman(y, fc, varargin{:});
