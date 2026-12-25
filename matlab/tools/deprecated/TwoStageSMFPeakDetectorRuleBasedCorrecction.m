function varargout = TwoStageSMFPeakDetectorRuleBasedCorrecction(varargin)
% TwoStageSMFPeakDetectorRuleBasedCorrecction - Deprecated: use peak_det_two_stage_matched_filter instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('TwoStageSMFPeakDetectorRuleBasedCorrecction has been deprecated. Use peak_det_two_stage_matched_filter instead.');
[varargout{1:nargout}] = peak_det_two_stage_matched_filter(varargin{:});
