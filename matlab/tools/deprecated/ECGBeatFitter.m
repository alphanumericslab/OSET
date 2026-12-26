function out = ECGBeatFitter(varargin)
% ECGBeatFitter - Deprecated: use ecg_beat_fitter_gmm_gui instead.
%
%   out = ECGBeatFitter(ECGmean, ECGsd, meanphase)
%   out = ECGBeatFitter(ECGmean, ECGsd, meanphase, ExpParamName)
%
%   Graphical user interface for ECG approximation with Gaussian kernels.
%   The arguments are passed unchanged to ecg_beat_fitter_gmm_gui:
%     ECGmean: Mean ECG beat (vector; any amplitude unit).
%     ECGsd: Standard deviation of the beat (same length and units; [] for
%         none).
%     meanphase: Cardiac phase (rad, in [-pi, pi]) of each sample of the beat.
%     ExpParamName (optional): Name of the base-workspace variable that also
%         receives the exported parameters (default 'OptimumParams').
%     out: The fitted parameters [alpha_1..L, b_1..L, theta_1..L] (amplitudes
%         in the units of ECGmean, widths and centers in rad); [] if the
%         window is canceled or closed.
%
% Revision History:
%   2026 (v5.1.0): Help corrected: it gave a call with the arguments (ECG,
%       Phase, ExpParamName), which the wrapper (and the legacy function) does
%       not accept: the second argument is the standard deviation of the beat.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGBeatFitter has been deprecated. Use ecg_beat_fitter_gmm_gui instead.');

out = ecg_beat_fitter_gmm_gui(varargin{:});
