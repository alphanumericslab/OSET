function varargout = Synth_EEG(varargin)
% Synth_EEG - Deprecated: use eeg_gen_ar instead.
%
% Synth_EEG(sig, fs, duration, win, AR_ord) is eeg_gen_ar(sig, fs, duration, win, AR_ord,
% 'unit-variance'): the legacy unit-variance driving noise with a zero filter state per window
% (eeg_gen_ar defaults to 'stationary-power').
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('Synth_EEG has been deprecated. Use eeg_gen_ar instead.');
[varargout{1:nargout}] = eeg_gen_ar(varargin{:}, 'unit-variance');
