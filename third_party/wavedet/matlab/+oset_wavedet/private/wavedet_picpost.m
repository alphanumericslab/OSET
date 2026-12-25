function p = wavedet_picpost(sig, time)
% wavedet_picpost - The peak of a signal nearest to its start (picpost.m).
%
%   A peak (maximum or minimum) is a sign change (or zero) of the first
%   difference: the first k with diff(k) * diff(k + 1) <= 0 marks the
%   extremum at sig(k + 1). wavedet uses it to find the first peak of the
%   wavelet transform after a given sample (e.g. the W2 peak after the R
%   peak).
%
% Syntax:
%   p = wavedet_picpost(sig, time)
%
% Inputs:
%   sig - column vector that starts at sample time
%   time - sample number of the first element of sig
%
% Outputs:
%   p - sample number of the peak, or []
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

p = [];
der = diff(sig(:));
if numel(der) < 2
    return
end
% First sign change of the slope; der(k) and der(k + 1) meet at sig(k + 1), i.e. sample time + k.
nz = find(der(1 : end - 1) .* der(2 : end) <= 0, 1);
if isempty(nz)
    return
end
p = time + nz;
end
