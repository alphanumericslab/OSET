function on = wavedet_searchon(piconset, sig, K)
% wavedet_searchon - Wave onset before a modulus maximum of the WT (ecg-kit searchon.m).
%
%   The onset rule of Martinez et al. 2004 (sec. II-D.2 and Appendix): from
%   the modulus maximum of the first wave, the onset is the sample nearest to
%   piconset where |WT| < |WT(piconset)|/K or |WT| has a local minimum; the
%   window start if neither occurs; [] if piconset is [] or the window empty.
%   The threshold follows the decay of the slope towards the isoelectric line;
%   the local minimum stops the search when a preceding wave keeps |WT| above
%   the threshold. K is set per wave (QRS, P, T) by the caller.
%
%   Inherited quirk, kept faithful as in wavedet: ind1 is a true distance from
%   piconset, but ind2 (buscamin on the reversed window) is one less than the
%   distance of the minimum, so an onset set by the local minimum lands one
%   sample after it, inside the wave.
%
% Syntax:
%   on = wavedet_searchon(piconset, sig, K)
%
% Inputs:
%   piconset - sample number of the WT peak ([] allowed)
%   sig - the WT from the start of the search window to the modulus maximum
%         at piconset (column)
%   K - threshold factor
%
% Outputs:
%   on - sample number of the onset, or []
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
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version (_wavedet/_mat.py).
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

on = [];
if isempty(piconset) || isempty(sig)
    return
end
% Threshold reference: the modulus at the maximum; search backwards from the sample before it.
maxderon = abs(sig(end));
r = flipud(sig(1 : end - 1));
ind1 = find(abs(r) < maxderon / K, 1); % distance of the first sample below the threshold
ind2 = wavedet_buscamin(r); % local minimum of |WT| (one less than its distance, see above)
% Neither found: the start of the window; else the nearer of the two.
if isempty(ind1) && isempty(ind2)
    on = piconset - numel(sig) + 1;
elseif isempty(ind1)
    on = piconset - ind2;
elseif isempty(ind2)
    on = piconset - ind1;
else
    on = piconset - min(ind1, ind2);
end
end
