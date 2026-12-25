function p = paths()
% paths - Folders used by the parity test machinery.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

p.reference = fileparts(fileparts(mfilename('fullpath')));
p.cases = fullfile(p.reference, 'cases');
p.inputs = fullfile(p.reference, 'inputs');
p.data = fullfile(p.reference, 'data');
p.matlab = fullfile(p.reference, '..', '..', 'matlab');
end
