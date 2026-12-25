function idx = wavedet_modmax(x, threshold, signo)
% wavedet_modmax - Modulus maxima of a signal (ecg-kit common/modmax.m with first_samp = 2).
%
%   The modulus maxima of the WT mark the steepest slopes of the smoothed ECG
%   (Martinez et al. 2004, sec. II-A); signo selects the maxima of one sign (+1
%   positive, -1 negative, 0 both).
%
%   In wavedet x is the dyadic wavelet transform of the ECG at one scale: the
%   QRS, P and T waves give pairs of modulus maxima of opposite signs around
%   their peaks (zero crossings of the WT), and their onsets and ends are
%   searched outwards from the outer maxima (wavedet_searchon, wavedet_searchoff).
%
%   A modulus maximum at c (2 <= c <= numel(x)-1) has |x(c)| >= |x(c-1)|,
%   |x(c)| > |x(c+1)|, |x(c)| >= threshold and sign(x(c))*signo >= 0.
%
% Syntax:
%   idx = wavedet_modmax(x, threshold, signo)
%
% Inputs:
%   x - signal, usually the WT at one scale (vector)
%   threshold - minimum modulus ([] or omitted: 0)
%   signo - +1 maxima, -1 minima, 0 both ([] or omitted: 0)
%
% Outputs:
%   idx - 1-based indexes of the modulus maxima (column, possibly empty)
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

if nargin < 2 || isempty(threshold)
    threshold = 0;
end
if nargin < 3 || isempty(signo)
    signo = 0;
end
x = x(:);
% No interior sample, no maximum.
if numel(x) <= 2
    idx = zeros(0, 1);
    return
end
a = abs(x);
% Interior samples only (c - 1 and c + 1 exist); the asymmetric >= / > keeps one
% sample of a flat-topped maximum (its last one); signo 0 accepts either sign.
c = a(2 : end - 1);
m = (c >= a(1 : end - 2)) & (c > a(3 : end)) & (c >= threshold) & (sign(x(2 : end - 1)) * signo >= 0);
idx = find(m) + 1; % back to indexes of x
end
