function p = test_data_path(varargin)
% test_data_path - Full path of a file or folder in datasets/test-data.
%
% Syntax:
%   p = test_data_path(part1, part2, ...)
%
% datasets/test-data holds external and private recordings (not in the repository) used by
% some research scripts in under-development/. The scripts read them with
% test_data_path, so that no machine-specific path appears in the code. Copy the files listed
% in datasets/test-data/README.md into this folder, keeping the listed subfolders.
%
% Inputs:
%   part1, part2, ... : subfolder and file names (character vectors), as in fullfile
%
% Output:
%   p : full path of datasets/test-data/part1/part2/...
%
% Example:
%   x = audioread(test_data_path('Acoustic_1D_Doppler_OneDrive', '46(Good).wav'));
%
% Revision History:
%   2026: First release
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

p = fullfile(fileparts(mfilename('fullpath')), varargin{:});
end
