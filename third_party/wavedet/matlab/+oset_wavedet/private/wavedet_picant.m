function p = wavedet_picant(sig, time)
% wavedet_picant - The peak of a signal nearest to its end (picant.m)
%
%   Used by wavedet to find the wave peak (modulus maximum or signal extremum)
%   just before a given sample, e.g. the last peak of the WT before the QRS
%   fiducial. A peak is a sign change (or zero) of the first difference; the
%   search runs backwards from the last sample.
%
% Syntax:
%   p = wavedet_picant(sig, time)
%
% Inputs:
%   sig: Vector that ends at sample time
%   time: Sample number of the last element of sig
%
% Outputs:
%   p: Sample number of the peak nearest to time, or [] (also for fewer than
%       3 samples)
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

p = [];
% Search backwards from the end.
der = diff(flipud(sig(:)));
if numel(der) < 2
    return
end
% The first sign change of the reversed difference: s(nz + 1) of the reversed signal, nz samples before time.
nz = find(der(1 : end - 1) .* der(2 : end) <= 0, 1);
if isempty(nz)
    return
end
p = time - nz;
end
