function index = wavedet_zerocros(x)
% wavedet_zerocros - First zero crossing of a signal (wavedet zerocros.m).
%
%   A wave peak is a zero crossing of the WT between two modulus maxima of
%   opposite sign (Martinez et al. 2004, sec. II-A). The 1-based index of the
%   sample of smaller modulus at the first sign change (or zero) of x; [] when
%   there is none.
%
% Syntax:
%   index = wavedet_zerocros(x)
%
% Inputs:
%   x - column vector
%
% Outputs:
%   index - 1-based index, or []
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

index = [];
if numel(x) < 2
    return
end
% A product <= 0 of consecutive samples is a sign change or a zero (an exactly zero WT counts as a crossing).
nz = find(x(2 : end) .* x(1 : end - 1) <= 0, 1);
if isempty(nz)
    return
end
index = nz;
% Of the two samples around the crossing, the one nearer to zero.
if abs(x(index)) > abs(x(index + 1))
    index = index + 1;
end
end
