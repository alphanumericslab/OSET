function ind = ChannelIndex6(x, ff, th) %#ok<INUSD,STOUT>
% ChannelIndex6 - Deprecated: merged into ChannelIndex8 (now sqi_hr_deviation).
%
%   The legacy index (channel selection by peak detection, 2008) was never
%   computed: its peak-count and heart-rate lines were commented out and it
%   returned zeros. The peak-based idea is implemented by sqi_hr_deviation
%   (formerly ChannelIndex8). This wrapper only prints a warning: it computes
%   nothing and assigns no output (requesting ind is an error).
%
% Revision History:
%   2008: First release
%   2026: Deprecated with an empty body (merged into ChannelIndex8)
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex6 has been deprecated: it has been merged into ChannelIndex8. Use sqi_hr_deviation instead.');
