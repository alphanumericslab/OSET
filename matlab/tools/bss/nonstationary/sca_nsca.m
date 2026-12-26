function [y, W, A] = sca_nsca(x, f1, f2, I, order)
% sca_nsca - Components ranked by in-band (spectral) energy versus energy over selected samples (nonstationary).
%
%   Combines spectral component analysis (SCA) and nonstationary component
%   analysis (NSCA) in a single generalized eigenvalue decomposition. Two
%   second-order matrices of the channels are formed:
%     B = xx*xx'/T, the power of x within the normalized frequency band
%         [f1, f2], where xx is x band-pass filtered by DFT masking
%         (bp_filter_dft) over the whole record;
%     C = x(:, I)*x(:, I)'/length(I), the (non-centred) correlation of x over
%         the samples I, e.g. the segments where a transient or artifact is
%         active.
%   The separating vectors w are the generalized eigenvectors of the pair,
%   sorted by descending generalized eigenvalue:
%     'forward':  B*w = lambda*C*w; the first components have the largest
%                 in-band energy relative to their energy over I (spectrally
%                 desired, quiet during I);
%     'backward': C*w = lambda*B*w; the first components have the largest
%                 energy over I relative to their in-band energy
%                 (nonstationary, out of band).
%   This ranking is the building block of the deflation subspace
%   decomposition of the reference, where the first or last components are
%   kept or removed before back-projection with A.
%
% Syntax:
%   [y, W, A] = sca_nsca(x, f1, f2, I, order)
%
% Inputs:
%   x: multichannel signal, (N x T) matrix, N channels by T samples (any
%       amplitude unit, the same for all channels).
%   f1, f2: lower and upper edges of the frequency band of interest,
%       normalized by the sampling frequency (0 <= f1 <= f2 <= 0.5), e.g.
%       f1 = 8/fs and f2 = 12/fs for the alpha band of an EEG sampled at fs.
%   I: sample indices (vector of integers in 1:T) of the nonstationary
%       segment, used for C.
%   order: ranking direction, 'forward' (in-band over nonstationary energy)
%       or 'backward' (nonstationary over in-band energy).
%
% Outputs:
%   y: ranked components, (N x T) matrix, y = W*x (dimensionless: W is
%       normalized by the second matrix of the pair, see gevd_spd).
%   W: separating (extraction) matrix, (N x N); its rows are the
%       generalized eigenvectors, sorted by descending generalized
%       eigenvalue (inverse units of x).
%   A: mixing matrix, (N x N), A = pinv(W) (units of x).
%
% Notes:
%   - The generalized eigenvalue decomposition is gevd_spd: the second
%     matrix (C for 'forward', B for 'backward') is regularized when its
%     smallest eigenvalue is <= sqrt(eps) times its largest one (e.g. fewer
%     samples in I than channels, or a band so narrow that B is rank
%     deficient); otherwise the result is identical to eig(., ., 'chol').
%   - The signs are deterministic (generalized eigenvectors are defined up
%     to a sign): the entry of largest magnitude of each row of W is
%     positive (gevd_spd with fix_signs = true), so that MATLAB and Python
%     give identical y, W and A.
%   - An order other than 'forward' or 'backward' raises 'sca_nsca:order'.
%
% Example:
%   % EEG-like channels (fs = 250 Hz): rank the components by alpha-band
%   % (8-12 Hz) energy relative to their energy during samples 1001-1500
%   % (e.g. a blink interval)
%   fs = 250; [y, W, A] = sca_nsca(x, 8/fs, 12/fs, 1001 : 1500, 'forward');
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi, "A deflation procedure for
%   subspace decomposition," IEEE Transactions on Signal Processing, vol.
%   58, no. 4, pp. 2363-2374, 2010. doi: 10.1109/tsp.2009.2037353
%
% Revision History:
%   2009: First release.
%   2023: Renamed from deprecated version SCA_NSCA.
%   2026: Renamed sca_nsca (was sca_nsca_component_analysis; no alias); the
%       deprecated SCA_NSCA calls it. Shared generalized eigenvalue
%       decomposition gevd_spd (the second matrix regularized when it is not
%       positive definite; results unchanged otherwise). Explicit error for
%       an unknown order.
%   2026: Deterministic signs of the components (the entry of largest
%       magnitude of each row of W is positive), so that MATLAB and Python
%       give identical results.
%   2026 (v5.1.0): The former name sca_nsca_component_analysis is kept
%       as a deprecated wrapper (matlab/tools/deprecated; version 5.0.0
%       had dropped it).
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% In-band power matrix: DFT band-pass over the whole record, symmetrized
xx = bp_filter_dft(x, f1, f2);
B = xx * xx' / size(xx, 2);
B = (B + B') / 2;

% Non-centered correlation over the nonstationary samples (the channel means
% are kept, unlike cov), symmetrized
% C = cov(x(:, I)');
C = x(:, I) * x(:, I)' / length(I);
C = (C + C') / 2;

% Generalized eigenvalue decomposition (gevd_spd: second matrix regularized
% if it is not positive definite), descending eigenvalues, deterministic
% signs; 'forward' ranks in-band over nonstationary energy, 'backward' the
% reverse
if isequal(order, 'forward')
    W = gevd_spd(B, C, true);
elseif isequal(order, 'backward')
    W = gevd_spd(C, B, true);
else
    error('sca_nsca:order', 'order must be ''forward'' or ''backward''.');
end

% Mixing matrix (pseudo-inverse of the extraction matrix)
A = pinv(W);

% Components
y = W * x;
end
