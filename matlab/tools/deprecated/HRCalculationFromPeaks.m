function varargout = HRCalculationFromPeaks(varargin)
% HRCalculationFromPeaks - Deprecated: use hr_from_peaks instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('HRCalculationFromPeaks has been deprecated. Use hr_from_peaks instead.');
[varargout{1:nargout}] = hr_from_peaks(varargin{:});
