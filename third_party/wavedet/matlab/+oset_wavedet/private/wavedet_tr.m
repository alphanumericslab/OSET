function t = wavedet_tr(x)
% wavedet_tr - MATLAB `if x` as a logical value: false for [], an error for NaN
%
%   The original wavedet tests values that can be empty (a search that
%   found nothing, or a comparison with an empty position) with `if x`.
%   wavedet_tr(x) states that test explicitly and gives a logical scalar
%   that can also be stored (hay = wavedet_tr(hay) in wavedet_twavef): an
%   empty value is false, a nonzero value true, and NaN raises an error, as
%   `if NaN` does in the original (Python: truth in _wavedet/_mat.py).
%
% Syntax:
%   t = wavedet_tr(x)
%
% Inputs:
%   x - scalar or []
%
% Outputs:
%   t - logical scalar
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: Python port (ecg-diagnosis project, R99) and MATLAB port of the
%       Python version, moved to OSET
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(x)
    t = false;
else
    t = logical(x);
end
end
