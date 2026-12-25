function noise = NoiseGenerator(noisetype, SignalPower, SNR, N, varargin)
% NoiseGenerator - Deprecated: use biosignal_noise_gen instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('NoiseGenerator has been deprecated. Use biosignal_noise_gen instead.');
noise = biosignal_noise_gen(noisetype, SignalPower, SNR, N, varargin{:});
