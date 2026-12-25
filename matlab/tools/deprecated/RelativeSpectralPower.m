function ratios = RelativeSpectralPower(x, fs, freqs, Q_factor)
% RelativeSpectralPower - Deprecated: use relative_spectral_power instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('RelativeSpectralPower has been deprecated. Use relative_spectral_power instead.');
ratios = relative_spectral_power(x, fs, freqs, Q_factor);
