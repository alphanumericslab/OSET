function varargout = ECGBeatFitterAuto0(ecg_mean, phase)
% ECGBeatFitterAuto0 - Deprecated: use ecg_beat_fitter_gmm_auto_segments instead.
%
%   ECGBeatFitterAuto0(ecg_mean, phase) keeps the legacy segment energy
%   threshold (0.0002 of the beat energy) and the legacy rule selection
%   (smallest error, singular fits included) of
%   ecg_beat_fitter_gmm_auto_segments.
%
% Revision History:
%   2026: Passes the legacy segment energy threshold 0.0002
%       (min_segment_energy) and rank_tol = 0 (no singular fit skipped), which
%       ecg_beat_fitter_gmm_auto_segments no longer uses by default.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGBeatFitterAuto0 has been deprecated. Use ecg_beat_fitter_gmm_auto_segments instead.');
[varargout{1:nargout}] = ecg_beat_fitter_gmm_auto_segments(ecg_mean, phase, 0.0002, 0);
