function [s, W, A, B, C] = notch_filter_sca(x, fc, Q, fs)
% notch_filter_sca - Multichannel power-line removal by spectral component analysis (SCA) with notch filters.
%   Spatial (multichannel) separation of the power-line interference and
%   its harmonics. The channels are first notch filtered (second-order IIR
%   notches at each frequency fc(k), applied forward and backward), which
%   gives the covariance B of the signal without the interference; C is the
%   covariance of the input. The generalized eigenvalue decomposition of
%   the pair (B, C) finds the spatial filters W (rows) that maximize the
%   ratio w'*B*w / w'*C*w, the fraction of each component's power that
%   survives the notches. Sorted in descending order, the first components
%   s = W*x are nearly free of interference and the last ones concentrate
%   it. Unlike channel-wise notching, the components are not filtered:
%   removing the last components and back-projecting with A (x_clean =
%   A(:, 1:m)*s(1:m, :)) suppresses the interference while leaving the
%   spectrum of the other components intact at the notch frequencies.
%   The generalized-eigenvalue subspace decomposition follows Sameni et
%   al. (2010), here with a notch-filtered covariance.
%
% Syntax:
%   [s, W, A, B, C] = notch_filter_sca(x, fc, Q, fs)
%
% Inputs:
%   x: Multichannel input signal, channels x samples. Any amplitude unit.
%   fc: Notch frequencies (Hz), vector (e.g. [50 100 150]).
%   Q: Quality factors of the notches, one per frequency (fc(k)/Q(k) is the
%       -3 dB bandwidth of a single pass; the forward-backward filter is
%       somewhat narrower).
%   fs: Sampling frequency (Hz).
%
% Outputs:
%   s: Separated components s = W*x, channels x samples, sorted by
%       decreasing ratio of notch-filtered to total power (the last ones
%       carry the interference); dimensionless, with unit variance.
%   W: Separating (unmixing) matrix, channels x channels, normalized to
%       W*C*W' = I (inverse units of x).
%   A: Mixing matrix, the pseudo-inverse of W (x = A*s; units of x).
%   B: Covariance matrix of the notch-filtered signal (units of x^2).
%   C: Covariance matrix of the input signal (units of x^2).
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%   DSP System Toolbox (iirnotch)
%
% Notes:
%   The generalized eigenvectors are defined up to a sign; the signs are
%   made deterministic (the entry of largest magnitude of each row of W is
%   positive; gevd_spd with fix_signs = true), so that MATLAB and Python
%   give identical s, W and A. C is regularized by gevd_spd when it is not
%   positive definite (e.g. linearly dependent channels); the result is
%   otherwise that of eig(B, C, 'chol').
%
% Example:
%   % 12-lead ECG at fs = 500 Hz; drop the component with the most 50 Hz
%   [s, W, A] = notch_filter_sca(ecg12, [50 100], [30 30], 500);
%   ecg_clean = A(:, 1:end-1) * s(1:end-1, :);
%
% References:
%   R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for
%   subspace decomposition", IEEE Transactions on Signal Processing,
%   vol. 58, no. 4, pp. 2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
%
% Revision History:
%   2019: First release
%   2023: Removed channel loop and used matrix form; renamed from deprecated version MultichannelNotchFilter
%   2026: Renamed notch_filter_sca and moved to generic/filters (was
%       bss/spectral/sca_notch_filter; no alias); the deprecated
%       MultichannelNotchFilter calls it. Shared generalized eigenvalue
%       decomposition gevd_spd (C regularized when it is not positive
%       definite; results unchanged otherwise).
%   2026: Deterministic signs of the components (the entry of largest
%       magnitude of each row of W is positive), so that MATLAB and Python
%       give identical results.
%   2026 (v5.1.0): The former name sca_notch_filter is kept
%       as a deprecated wrapper (matlab/tools/deprecated; version 5.0.0
%       had dropped it).
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2019-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Cascade of zero-phase notches: y is x without the interference
y = x;

for k = 1 : length(fc)
    % Notch frequency normalized to Nyquist and its single-pass -3 dB bandwidth
    Wc = fc(k)/(fs/2);
    BW = Wc/Q(k);

    [b_notch_filter, a_notch_filter] = iirnotch(Wc, BW);

    y = filtfilt(b_notch_filter, a_notch_filter, y')';
end

% Spatial covariances of the notch-filtered and of the input signals,
% symmetrized against rounding
B = cov(y');
C = cov(x');

B = (B + B') / 2;
C = (C + C') / 2;

% Spatial filters maximizing the notch-filtered to total power ratio
% (generalized eigenvectors of (B, C), descending; C regularized by
% gevd_spd if it is not positive definite), deterministic signs
W = gevd_spd(B, C, true);
A = pinv(W);

% Components, from the most to the least interference-free
s = W * x;
