function i = wavedet_buscamin(x)
% wavedet_buscamin - First local minimum of |x| among the interior samples (buscamin.m)
%
%   In wavedet, a wave onset or end is the first sample where the wavelet
%   transform |WT| falls below a threshold or reaches a local minimum,
%   whichever comes first (Martinez et al. 2004). This helper finds
%   that local minimum: the first interior sample whose |x| is not larger than
%   either neighbour (a plateau counts at its first sample).
%
% Syntax:
%   i = wavedet_buscamin(x)
%
% Inputs:
%   x: Vector (the WT excerpt searched, from the start of the search)
%
% Outputs:
%   i: Index of the first interior local minimum of |x|: the 1-based index
%       into x(2:end-1) that buscamin.m returns (one less than its index in
%       x); [] if none (also for fewer than 3 samples)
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

i = [];
a = abs(x(:));
if numel(a) < 3 % one interior sample and its two neighbours at least
    return
end
% Interior samples not above either neighbour.
lm = (a(2 : end - 1) <= a(1 : end - 2)) & (a(2 : end - 1) <= a(3 : end));
i = find(lm, 1);
end
