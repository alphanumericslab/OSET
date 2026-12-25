function n = ColoredNoise(sd,Len,fs,beta)
% ColoredNoise - Deprecated: use colored_noise_gen instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ColoredNoise has been deprecated. Use colored_noise_gen instead.');
n = colored_noise_gen(sd,Len,fs,beta);
