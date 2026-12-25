% example_binary_signal_io - Write a multichannel signal to an OSET binary file
%   and read it back.
%
% Revision History:
%   2019: First release (testMatToBinaryFileConverter)
%   2026: Renamed (snake_case); write_binary_signal and read_binary_signal
%       replace MatToBinaryFileConverter and ReadBinaryFile; the file is
%       written to the temporary folder. Python twin:
%       python/examples/generic/example_binary_signal_io.py
%   2026: Renamed from test_binary_signal_io (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Write a multichannel signal to an OSET binary file and read it back
% OSET provides a simple binary file format for multichannel signals (a header with the sampling
% frequency and the data size, followed by the samples), written by `write_binary_signal` and read
% by `read_binary_signal`. This example writes a random 5-channel signal to a temporary file, reads
% it back and checks that the data and the sampling frequency are unchanged.

clear
close all
clc

%% Write, read and compare
fs = 1200.0; % sampling frequency (Hz), stored in the file header
x = randn(5, 500);
fname = fullfile(tempdir, 'oset_sample_binary_file.bin');
[status1, count] = write_binary_signal(x, fs, fname);

[xx, ffs, status2] = read_binary_signal(fname);
delete(fname);

same_fs = isequal(fs, ffs)
same_data = isequal(x, xx)
