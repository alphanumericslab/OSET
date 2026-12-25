function varargout = DataScalingQuantization(varargin)
% DataScalingQuantization - Deprecated: use data_scaling_quantization instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('DataScalingQuantization has been deprecated. Use data_scaling_quantization instead.');
[varargout{1:nargout}] = data_scaling_quantization(varargin{:});
