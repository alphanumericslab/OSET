function w = wavedet_wavt5(x, q)
% wavedet_wavt5 - the five WT scales by causal FIR filtering (wavt5.m)
%
%   Scale k of the undecimated quadratic-spline wavelet transform is the
%   signal filtered by the equivalent FIR filter q{k} of the a trous cascade
%   (causal, zero initial state, as filter() in wavt5.m). Column k is
%   therefore delayed by (numel(q{k}) - 1)/2 samples (compensated by the
%   caller) and its first numel(q{k}) - 1 rows are the filter transient.
%
% Syntax:
%   w = wavedet_wavt5(x, q)
%
% Inputs:
%   x - signal (vector)
%   q - 1 x 5 cell of FIR filters (wavedet_filters)
%
% Outputs:
%   w - numel(x) x 5 (columns = scales 1..5)
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: Python port (ecg-diagnosis project) and MATLAB port of the Python
%       version, kept in sync with it
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = x(:);
w = zeros(numel(x), numel(q));
for k = 1 : numel(q)
    w(:, k) = scipy_lfilter(q{k}, 1, x).';
end
end
