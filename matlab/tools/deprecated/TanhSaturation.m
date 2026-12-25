function y = TanhSaturation(x, ksigma)
% TanhSaturation - Deprecated: use saturation_tanh instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('TanhSaturation has been deprecated. Use saturation_tanh instead.');
y = saturation_tanh(x, ksigma);
