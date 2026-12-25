function [dipole, teta]= DipoleGeneratorStochastic(N, fs, f, f_deviations, alphai, delta_alphai, bi, delta_bi, tetai, delta_tetai, teta0)
% DipoleGeneratorStochastic - Deprecated: use vcg_gen_stochastic instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('DipoleGeneratorStochastic has been deprecated. Use vcg_gen_stochastic instead.');
[dipole, teta]= vcg_gen_stochastic(N, fs, f, f_deviations, alphai, delta_alphai, bi, delta_bi, tetai, delta_tetai, teta0);
