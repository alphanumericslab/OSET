function [status, count] = MatToBinaryFileConverter(x, fs, ofname)
% MatToBinaryFileConverter - Deprecated: use write_binary_signal instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('MatToBinaryFileConverter has been deprecated. Use write_binary_signal instead.');
[status, count] = write_binary_signal(x, fs, ofname);
