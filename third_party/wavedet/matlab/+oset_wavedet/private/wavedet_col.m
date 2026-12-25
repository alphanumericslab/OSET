function v = wavedet_col(w, i, s)
% wavedet_col - The WT value w(i, s), empty for an empty index.
%
%   Reads one wavelet-transform coefficient with the index checks of the
%   Python port (col in third_party/wavedet/python/src/oset_wavedet/_mat.py),
%   so that both implementations of wavedet fail, or return empty, on the
%   same beats: empty when i is empty (a mark not found); a NaN,
%   non-integer or out-of-range i raises an error (identifier
%   wavedet:matlab), as MATLAB indexing does in the original wavedet.
%
% Syntax:
%   v = wavedet_col(w, i, s)
%
% Inputs:
%   w - WT matrix (samples x scales)
%   i - 1-based row ([] allowed)
%   s - column (scale)
%
% Outputs:
%   v - scalar, or [] when i is empty
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(i)
    v = [];
    return
end
% MATLAB's own indexing messages, under the wavedet:matlab identifier on which the caller skips the lead.
if isnan(i) || i ~= floor(i)
    error('wavedet:matlab', 'Array indices must be positive integers or logical values.');
end
if i < 1 || i > size(w, 1)
    error('wavedet:matlab', 'Index exceeds the number of array elements.');
end
v = w(i, s);
end
