function off = wavedet_searchoff(picoffset, sig, K)
% wavedet_searchoff - Wave end after a WT modulus maximum (wavedet searchoff.m).
%
%   The mirror of searchon: the sample nearest after picoffset where
%   |WT| < |WT(picoffset)|/K or |WT| has a local minimum; the window end if
%   neither occurs; [] if picoffset is [] or the window empty.
%
%   The same inherited quirk as searchon, kept faithful: an end set by the
%   local minimum lands one sample before it, inside the wave.
%
%   In wavedet (Martinez et al. 2004) a wave ends after the last modulus
%   maximum of its wavelet transform, where |WT| falls below a fraction 1/K of
%   that maximum or reaches a local minimum, whichever comes first.
%
% Syntax:
%   off = wavedet_searchoff(picoffset, sig, K)
%
% Inputs:
%   picoffset - sample number of the WT peak ([] allowed)
%   sig - WT excerpt starting at picoffset (column)
%   K - threshold factor
%
% Outputs:
%   off - sample number of the end, or []
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581.
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

off = [];
if isempty(picoffset) || isempty(sig)
    return
end
% Threshold reference: the modulus at the maximum; search forwards from the sample after it.
maxderoff = abs(sig(1));
r = sig(2 : end);
ind1 = find(abs(r) < maxderoff / K, 1);
ind2 = wavedet_buscamin(r);
% Neither found: the end of the window; else the nearer of the two.
if isempty(ind1) && isempty(ind2)
    off = picoffset + numel(sig) - 1;
elseif isempty(ind1)
    off = picoffset + ind2;
elseif isempty(ind2)
    off = picoffset + ind1;
else
    off = picoffset + min(ind1, ind2);
end
end
