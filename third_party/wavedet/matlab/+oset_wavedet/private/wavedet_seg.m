function v = wavedet_seg(w, a, b, s)
% wavedet_seg - The excerpt w(a:b, s) with the semantics of the Python reference (seg)
%
%   The wavedet port takes excerpts of the wavelet transform with bounds that
%   may be empty, non-integer or out of range. This helper gives them one
%   behaviour in MATLAB and Python, that of MATLAB indexing in the original:
%   empty when a or b is empty or b < a; a is rounded up and b down (a colon
%   range a:b of non-integers); an index outside the rows of w (or a NaN
%   bound) raises an error, as MATLAB indexing does in the original
%   (wavedet_interface.m then skips the lead).
%
% Syntax:
%   v = wavedet_seg(w, a, b)        % w a vector
%   v = wavedet_seg(w, a, b, s)     % column s of the WT matrix w
%
% Inputs:
%   w: WT matrix (samples x scales) or a vector
%   a, b: 1-based first and last rows (scalars; [] allowed)
%   s: Column (scale), optional
%
% Outputs:
%   v: Column vector (0 x 1 when empty)
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo
%   Laguna (wavedet); Mariano Llamedo Soria (ecg-kit)
%   Reza Sameni, 2026: Python and MATLAB port, migration to OSET
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(a) || isempty(b)
    v = zeros(0, 1);
    return
end
if isnan(a) || isnan(b)
    error('wavedet:matlab', 'Array indices must be positive integers or logical values.');
end
% A colon range a:b of non-integers covers the integers from ceil(a) to floor(b).
a = ceil(a);
b = floor(b);
if b < a
    v = zeros(0, 1);
    return
end
if a < 1 || b > size(w, 1)
    error('wavedet:matlab', 'Index exceeds the number of array elements.');
end
if nargin < 4
    v = w(a : b);
    v = v(:);
else
    v = w(a : b, s);
end
end
