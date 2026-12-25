function [x, fs, status] = ReadBinaryFile(ifname)
% ReadBinaryFile - Deprecated: use read_binary_signal instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ReadBinaryFile has been deprecated. Use read_binary_signal instead.');
[x, fs, status] = read_binary_signal(ifname);
