function [status, count] = write_binary_signal(x, fs, ofname)
% write_binary_signal - Save a multichannel signal as a binary file (readable by read_binary_signal)
%   Writes a multichannel signal and its sampling frequency in a simple
%   binary format, a compact, language-independent exchange format for
%   long recordings (e.g. multichannel ECG or EEG) between MATLAB, Python
%   and C/C++ code; read_binary_signal reads it back.
%   The file holds a 24-byte header (see Notes) followed by the samples.
%   An existing file of the same name is overwritten.
%
% Syntax:
%   [status, count] = write_binary_signal(x, fs, ofname)
%
% Inputs:
%   x: Matrix of input data (channels x samples by convention; written
%       with its own size, so a column vector stays a column)
%       Any amplitude unit; the unit is not stored in the file.
%   fs: Sampling frequency (Hz)
%   ofname: Output file name (including path and extension)
%
% Outputs:
%   status: Status of the file write operation
%       0 - Write successful
%      -1 - File not closed
%      -2 - File not opened
%   count: Number of 8-byte elements written in the file (3 + numel(x))
%
% Notes:
%   File format, all little endian ('ieee-le'):
%     fs (8 bytes), 'double'
%     rows (8 bytes), 'uint64'
%     cols (8 bytes), 'double' (stored as a double, not uint64; kept for
%         compatibility with existing files)
%     data (rows x cols) x 8 bytes, 'double', column-wise (MATLAB order)
%
% Example:
%   fs = 500; x = randn(2, 10*fs);
%   [status, count] = write_binary_signal(x, fs, 'ecg.bin');
%   [y, fs2] = read_binary_signal('ecg.bin');   % y equals x
%
% Revision History:
%   2020: First release
%   2023: Renamed from deprecated version MatToBinaryFileConverter()
%
% Authors:
%   Reza Sameni, 2020-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[rows, cols] = size(x); % Get the dimensions of the input data
fileID = fopen(ofname, 'w+'); % Open the file for writing
if fileID >= 0
    % Header (fs, rows, cols), then the samples column-wise
    count = fwrite(fileID, fs, 'double', 'ieee-le'); % Write sampling frequency (8 bytes)
    count = count + fwrite(fileID, rows, 'uint64', 'ieee-le'); % Write number of rows (8 bytes)
    count = count + fwrite(fileID, cols, 'double', 'ieee-le'); % Write number of columns (8 bytes)
    count = count + fwrite(fileID, x, 'double', 'ieee-le'); % Write data (rows x cols) x 8 bytes, written column-wise
    status = fclose(fileID); % Close the file
else
    count = 0;
    status = -2; % File not opened
end
