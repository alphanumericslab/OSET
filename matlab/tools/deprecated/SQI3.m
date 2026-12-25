function varargout = SQI3(varargin)
% SQI3 - Deprecated: use sqi_rank_non_gaussianity instead.
%
%   SQI3(x) uses x as given (sqi_rank_non_gaussianity(x, false)), the
%   legacy behaviour.
%
% Revision History:
%   2026: Passes standardize = false (sqi_rank_non_gaussianity now
%       standardizes every channel by default). Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SQI3 has been deprecated. Use sqi_rank_non_gaussianity instead.');
if numel(varargin) < 2
    varargin{2} = false; % legacy: x used as given
end
[varargout{1:nargout}] = sqi_rank_non_gaussianity(varargin{:});
