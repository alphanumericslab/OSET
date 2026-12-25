function varargout = ECGBeatFitterAuto(varargin)
% ECGBeatFitterAuto - Deprecated: use ecg_beat_fitter_gmm_auto instead.
%
%   ECGBeatFitterAuto(ecg_mean, phase, approach, stopth, divisions, maxitr,
%   energyth, wlen) keeps the legacy significant-point rule (legacy = true)
%   of ecg_beat_fitter_gmm_auto.
%
% Revision History:
%   2026: Passes legacy = true: the significant points keep the rule of
%       ECGBeatFitterAuto (segment start advanced by one candidate per kept
%       point; first candidate stored twice when its single sample passes),
%       which ecg_beat_fitter_gmm_auto no longer uses by default.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGBeatFitterAuto has been deprecated. Use ecg_beat_fitter_gmm_auto instead.');
args = varargin;
if numel(args) < 9
    args(end + 1 : 9) = {[]};
end
args{10} = true; % legacy significant-point rule
[varargout{1:nargout}] = ecg_beat_fitter_gmm_auto(args{:});
