function [ecg, teta]= SingleChannelECGGeneratorStochastic(N, fs, f, f_deviations, alphai, delta_alphai, bi, delta_bi, tetai, delta_tetai, teta0)
% SingleChannelECGGeneratorStochastic - Deprecated: use ecg_gen_stochastic instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SingleChannelECGGeneratorStochastic has been deprecated. Use ecg_gen_stochastic instead.');
[ecg, teta]= ecg_gen_stochastic(N, fs, f, f_deviations, alphai, delta_alphai, bi, delta_bi, tetai, delta_tetai, teta0);
