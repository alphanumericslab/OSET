function [ECG, teta] = SingleChannelECGGenerator(teta, teta0, alphai, bi, tetai)
% SingleChannelECGGenerator - Deprecated: use ecg_gen_gmm instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SingleChannelECGGenerator has been deprecated. Use ecg_gen_gmm instead.');
[ECG, teta] = ecg_gen_gmm(teta, teta0, alphai, bi, tetai);
