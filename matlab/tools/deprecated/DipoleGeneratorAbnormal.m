function [dipole, teta]= DipoleGeneratorAbnormal(N,fs,f,alphai,bi,tetai,teta0,STM,S0)
% DipoleGeneratorAbnormal - Deprecated: use vcg_gen_abnormal instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('DipoleGeneratorAbnormal has been deprecated. Use vcg_gen_abnormal instead.');
[dipole, teta]= vcg_gen_abnormal(N,fs,f,alphai,bi,tetai,teta0,STM,S0);
