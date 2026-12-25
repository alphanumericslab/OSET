function filt = wavedet_qs_mat_filters(fs)
% wavedet_qs_mat_filters - ecg-kit's cached wavelet filter banks ('wt_filters_5 scales_<fs> Hz.mat')
%
%   The five cascaded filters of qs_filter_design.m cached by ecg-kit for 100,
%   125, 128, 180, 250, 256, 257, 333, 360, 500 and 1000 Hz (used by
%   wavedet_3D.m:994-1027), read from wavedet_qs_filters.json in this folder.
%
% Syntax:
%   filt = wavedet_qs_mat_filters(fs)
%
% Inputs:
%   fs - sampling frequency (Hz), rounded to an integer
%
% Outputs:
%   filt - 1 x 5 struct array, fields b (numerator, row) and gd (the group
%          delay, in samples, of each stage of the cascade, row). An error
%          for a rate with no cached bank.
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: Python port (ecg-diagnosis project) and MATLAB port of the Python
%       version, kept in sync with it
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The cached ecg-kit banks, read once from wavedet_qs_filters.json.
persistent table
if isempty(table)
    txt = fileread(fullfile(fileparts(mfilename('fullpath')), 'wavedet_qs_filters.json'));
    table = jsondecode(txt);
end
% The table is keyed by the integer rate (JSON field names cannot start with a digit).
key = sprintf('x%d', np_round(fs));
if ~isfield(table, key)
    error('wavedet:qs_mat_filters', 'no cached ecg-kit filter bank for fs = %g Hz', fs);
end
% jsondecode returns a struct array when the stages have the same fields and sizes, else a cell array.
raw = table.(key);
filt = struct('b', cell(1, numel(raw)), 'gd', cell(1, numel(raw)));
for k = 1 : numel(raw)
    if iscell(raw)
        e = raw{k};
    else
        e = raw(k);
    end
    filt(k).b = double(e.b(:)).';
    filt(k).gd = double(e.gd(:)).';
end
end
