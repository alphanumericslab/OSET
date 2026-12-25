function path = wavedet_filter_path(fs, p)
% wavedet_filter_path - The wavelet filter bank wavedet uses at a sampling rate.
%
%   The filter bank used at fs: 'qspfilt5' (wavedet_3D.m:976-992), 'mat' (the
%   cached ecg-kit banks, wavedet_3D.m:994-1027) or 'general'.
%   p.filter_bank 'auto' takes qspfilt5 at its rates (200, 250, 360, 500 and
%   1000 Hz), else the cached bank (100, 125, 128, 180, 256, 257 and 333 Hz),
%   else the general design (the 250 Hz bank sinc-resampled to fs): the
%   preference order of wavedet_3D.m, with 'general' in place of the online
%   design. A named bank is used as given. An unknown name, and 'qspfilt5' or
%   'mat' at a rate they do not support, are errors (no silent fallback to the
%   general bank). A named 'mat' bank exists at 100, 125, 128, 180, 250, 256,
%   257, 333, 360, 500 and 1000 Hz.
%
% Syntax:
%   path = wavedet_filter_path(fs, p)
%
% Inputs:
%   fs - Sampling frequency (Hz); need not be an integer
%   p - Parameter struct; p.filter_bank is 'auto', 'qspfilt5', 'mat' or
%       'general'
%
% Outputs:
%   path - 'qspfilt5', 'mat' or 'general'. Errors (identifier
%          ecg_delineate_wavedet:filter_bank) for an unknown filter_bank and for
%          a named bank that does not support fs.
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it (fixes, help text and comments)
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% the filter_bank names (wavedet_3D.m's banks and the general design; 'auto' chooses among them)
banks = {'auto', 'qspfilt5', 'mat', 'general'};
fb = p.filter_bank;
if ~((ischar(fb) && isrow(fb)) || (isstring(fb) && isscalar(fb))) || ~any(strcmp(fb, banks))
    if ischar(fb) || isstring(fb)
        name = ['''' char(fb) '''']; % quoted as Python's repr of a string
    else
        name = mat2str(fb);
    end
    error('ecg_delineate_wavedet:filter_bank', 'unknown filter_bank %s (one of %s)', name, strjoin(banks, ', '));
end
fb = char(fb);
% Only an integer rate (to rounding error) has a qspfilt5 or cached bank.
fs_i = np_round(fs);
exact = abs(fs - fs_i) < 1e-9;
% Rates of the qspfilt5 design and of the cached ecg-kit banks
qsp = [200 250 360 500 1000];
mat = [100 125 128 180 250 256 257 333 360 500 1000];
% 'auto': the preference order of wavedet_3D.m (qspfilt5, cached, general)
if strcmp(fb, 'auto')
    if exact && any(fs_i == qsp)
        path = 'qspfilt5';
    elseif exact && any(fs_i == mat)
        path = 'mat';
    else
        path = 'general';
    end
    return
end
% A named bank must support fs: no silent fallback
if strcmp(fb, 'mat') && ~(exact && any(fs_i == mat))
    error('ecg_delineate_wavedet:filter_bank', 'no cached ecg-kit filter bank for fs = %g Hz', fs);
end
if strcmp(fb, 'qspfilt5') && ~(exact && any(fs_i == qsp))
    error('ecg_delineate_wavedet:filter_bank', 'filter_bank ''qspfilt5'' supports fs = %s Hz only, not %g Hz', ...
        strjoin(arrayfun(@num2str, qsp, 'UniformOutput', false), '/'), fs);
end
path = fb;
end
