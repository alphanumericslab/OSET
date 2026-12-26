function [y, criterion] = deflation_pica_den_wden(x, Itr, MM, T0, T1, TPTR, SORH, SCAL, NDEN, WNAME)
% deflation_pica_den_wden - Cardiac (e.g. maternal ECG) signal suppression from multichannel
%   recordings by deflation, using periodic component analysis and wavelet denoising.
%
%   Implements the deflation procedure of Sameni et al. (2010) with wavelet
%   shrinkage as the nonlinear denoiser. The channel means are removed first
%   and added back at the end. Each iteration then:
%     1. Periodic component analysis (PiCA): A = x(:,T0)*x(:,T1)'/n and
%        B = x(:,T0)*x(:,T0)'/n (n = length(T0)) are the covariances between
%        the sample pairs (T0, T1) of equal cardiac phase (one beat apart)
%        and at zero lag; the generalized eigenvectors of (A, B) in
%        descending order (gevd_spd) give the components ranked by
%        periodicity.
%     2. Denoising and deflation: the wavelet-denoised version (wden) of each
%        of the MM most periodic components is taken as its cardiac part and
%        subtracted from it.
%     3. The data are projected back to the channel space with pinv(W).
%   What remains after Itr iterations is the multichannel data without the
%   cardiac signal whose beats define T0 and T1, e.g. the fetal ECG and noise
%   after maternal ECG suppression in abdominal recordings.
%
% Syntax:
%   [y, criterion] = deflation_pica_den_wden(x, Itr, MM, T0, T1, TPTR, SORH, SCAL, NDEN, WNAME)
%
% Inputs:
%   x: Multichannel data (channels x samples; any amplitude unit).
%   Itr: Number of deflation iterations.
%   MM: Number of most periodic components denoised at each iteration
%       (1 <= MM <= number of channels).
%   T0, T1: Sample indexes (1-based, equal length) of equal cardiac phase,
%       T1 about one beat after T0 (e.g. from synchronous_phase_samples or
%       calculate_time_lags).
%   TPTR, SORH, SCAL, NDEN, WNAME: Wavelet denoising parameters of wden
%       (threshold selection rule, 's' or 'h' for soft or hard thresholding,
%       threshold rescaling, number of decomposition levels, wavelet name).
%
% Outputs:
%   y: Data after the deflation (channels x samples), channel means
%       included (units of x).
%   criterion: Periodicity criterion trace(A)/trace(B) (dimensionless) at each iteration
%       (1 x Itr), computed before the deflation of the iteration.
%
% Requirements:
%   Wavelet Toolbox (wden)
%
% Notes:
%   The generalized eigenvalue decomposition regularizes B when it is not
%   positive definite or is nearly singular (see gevd_spd); otherwise the
%   result is that of the Cholesky-based eig(A, B, 'chol').
%   The signs of the periodic components are deterministic (the entry of
%   largest magnitude of each row of W is positive; gevd_spd with fix_signs
%   = true), so that MATLAB and Python denoise the same components.
%
% Example:
%   % Maternal ECG suppression: one component per iteration, soft SURE
%   % thresholding with level-dependent noise estimate, 5 levels of 'sym4'
%   [T0, T1] = synchronous_phase_samples(peaks);
%   y = deflation_pica_den_wden(x, 2, 1, T0, T1, 'rigrsure', 's', 'mln', 5, 'sym4');
%
% References:
%   Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi. "A deflation
%   procedure for subspace decomposition." IEEE Transactions on Signal
%   Processing 58, no. 4 (2010): 2363-2374, doi:10.1109/TSP.2009.2037353.
%   Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi.
%   "Multichannel electrocardiogram decomposition using periodic component
%   analysis." IEEE Transactions on Biomedical Engineering 55, no. 8 (2008):
%   1935-1940, doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2019: First release (PeriodicDeflDecompositionWDEN).
%   2026: Renamed deflation_pica_den_wden and moved to bss/deflation; the
%       deprecated PeriodicDeflDecompositionWDEN calls it. Shared generalized
%       eigenvalue decomposition gevd_spd (B regularized when it is not
%       positive definite; results unchanged otherwise).
%   2026: Deterministic signs of the periodic components (the entry of
%       largest magnitude of each row of W is positive), so that MATLAB and
%       Python give identical results.
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2019-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

L2 = size(x,2);

% Channel mean removal (added back at the end)
mn = mean(x,2)*ones(1,L2);
x = x - mn;
criterion = zeros(1, Itr);
for i = 1 : Itr

    % Periodic component analysis: phase-matched lagged covariance A versus
    % zero-lag covariance B; the rows of W are ranked by periodicity
    A = x(:,T0)*x(:,T1)'/length(T0);
    B = x(:,T0)*x(:,T0)'/length(T0);

    A = (A+A')/2;
    B = (B+B')/2;

    criterion(i) = trace(A)/trace(B);

    % generalized eigenvalue decomposition (B regularized if needed),
    % descending eigenvalues, deterministic signs
    W = gevd_spd(A, B, true);
    x = W*x;

    % Deflation: the wavelet-denoised version of each of the MM most
    % periodic components is its cardiac part, which is subtracted
    for k = 1:MM
        est = wden(x(k,:), TPTR, SORH, SCAL, NDEN, WNAME);
        x(k,:) = x(k,:) - est;
    end

    % Back to the channel space
    x = pinv(W)*x;
end

% Restore the channel means
x = x + mn;

y = x;
