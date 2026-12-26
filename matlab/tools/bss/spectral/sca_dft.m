function [y, W, A] = sca_dft(x, fl, fu, varargin)
% sca_dft - Spectral component analysis (SCA) in the Fourier domain.
%   Extracts and ranks the linear mixtures of multichannel data that have
%   the largest fraction of their energy in a given frequency band.
%
%   SCA looks for the spatial filters w that maximize the Rayleigh
%   quotient (w'*B*w) / (w'*C*w), the ratio of the in-band energy to the
%   total energy of the component w'*x. Here the in-band matrix B is
%   computed directly from the DFT X of the channels: the sum of the outer
%   products X(:,k)*X(:,k)' over the bins k of the band, taken on the
%   positive half of the spectrum and doubled for the mirrored negative
%   frequencies (real part; DC and Nyquist counted once). C = x*x' is the
%   covariance of the raw data. By Parseval's relation, B/L is the energy
%   of the data restricted to the band (L: number of samples), so the
%   generalized eigenvalues of (B, C) are L times the in-band energy
%   fractions. The rows of W are the generalized eigenvectors, sorted by
%   decreasing eigenvalue (most band-concentrated component first). The
%   components y = W*x are mutually uncorrelated with unit energy
%   (W*C*W' = I, i.e. the sum of squares of each row of y is 1), and A
%   maps them back to the channels (x = A*y). Keeping the first rows of y
%   and A gives a band-specific subspace, e.g. to extract a rhythm such as
%   the EEG alpha band or to isolate (and remove) narrow-band interference
%   from multichannel recordings. The data are used as given (no mean
%   removal). sca_bp and sca_ma compute B from time-domain bandpass
%   filtered data instead.
%
% Syntax:
%   [y, W, A] = sca_dft(x, fl, fu)
%   [y, W, A] = sca_dft(x, fl, fu, legacy)
%
% Inputs:
%   x: Input data (channels x samples; any amplitude unit, the same for all
%       channels).
%   fl: Lower edge of the band, normalized by the sampling frequency (f/fs).
%   fu: Upper edge of the band, normalized by the sampling frequency (f/fs).
%       The band covers the DFT bins round(L*fl) ... round(L*fu) (L: number
%       of samples), limited to 0 ... floor(L/2) (DC to Nyquist). The bins
%       are counted twice (positive and negative frequencies), except DC
%       and the Nyquist bin, which are counted once.
%   legacy (optional): true to solve the generalized eigenvalue problem
%       with eig(B, C, 'chol') without regularization, as before 2026,
%       with the same deterministic signs (the band bins are the corrected
%       ones in both cases; see Revision History). Default ([] or false):
%       gevd_spd (see Notes).
%
% Outputs:
%   y: Spectral components (channels x samples), ranked by decreasing
%       fraction of their energy in the band (dimensionless: unit energy).
%   W: Extraction (separation) matrix (channels x channels), y = W*x
%       (inverse units of x).
%   A: Mixing matrix (channels x channels), pinv(W) (units of x).
%
% Notes:
%   The generalized eigenvalue decomposition of (B, C) is gevd_spd: when
%      the smallest eigenvalue of C is <= sqrt(eps)*lmax (lmax: its largest
%      eigenvalue), those eigenvalues are raised to sqrt(eps)*lmax;
%      otherwise the result is identical to eig(B, C, 'chol') (and to
%      legacy = true). With linearly dependent channels, the components in
%      the common null space of B and C are undefined (0/0).
%   The signs are deterministic (eigenvectors are defined up to a sign): the
%      entry of largest magnitude of each row of W is positive (gevd_spd
%      with fix_signs = true; the same rule with legacy = true), so that
%      MATLAB and Python give identical y, W and A.
%   spectral_component_analysis_dft is an alias of sca_dft (same arguments).
%
% Example:
%   % A 10 Hz (alpha-like) rhythm mixed with noise and a slow drift in 4 channels
%   fs = 250; t = (0 : 10*fs - 1) / fs;
%   s = [sin(2*pi*10*t); randn(size(t)); cumsum(randn(size(t)))/50];
%   x = randn(4, 3) * s + 0.1 * randn(4, length(t));
%   [y, W, A] = sca_dft(x, 8/fs, 12/fs);
%   % y(1, :) recovers the 10 Hz rhythm (up to sign and scale);
%   % A(:, 1) * y(1, :) is its contribution to the channels
%
% References:
%   Sameni, R., Jutten, C., & Shamsollahi, M. B. (2010). A deflation
%      procedure for subspace decomposition. IEEE Transactions on Signal
%      Processing, 58(4), 2363-2374, doi:10.1109/TSP.2009.2037353.
%   Parra, L., & Sajda, P. (2003). Blind source separation via generalized
%      eigenvalue decomposition. Journal of Machine Learning Research, 4,
%      1261-1269.
%
% Revision History:
%   2009: First release
%   2023: Renamed from deprecated version SCA. Corrected a frequency
%       binning bug.
%   2026: The band is the DFT bins round(L*fl) ... round(L*fu) (they were
%       used as 1-based indexes, one bin low), limited to DC ... Nyquist
%       (with fu > 0.5 the negative half was counted twice); DC and the
%       Nyquist bin are counted once, not twice.
%       Renamed sca_dft (spectral_component_analysis_dft remains as an
%       alias). Generalized eigenvalue decomposition by the shared gevd_spd
%       (C regularized when it is not positive definite; results unchanged
%       otherwise); new input legacy (the
%       previous eig(B, C, 'chol')).
%   2026: Deterministic signs of the components (the entry of largest
%       magnitude of each row of W is positive, also with legacy = true),
%       so that MATLAB and Python give identical results.
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional input legacy (4th); [] selects the default
if nargin > 3 && ~isempty(varargin{1})
    legacy = varargin{1};
    if ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
        error('sca_dft:legacy', 'legacy must be a logical scalar.');
    end
else
    legacy = false;
end

L2 = size(x,2);

% 0-based DFT bins of the frequency range of interest, limited to the
% positive half band (DC to Nyquist), as 1-based indexes of X
freq_bins = max(round(L2*fl), 0) : min(round(L2*fu), floor(L2/2));
freq_indexes = freq_bins + 1;

% Weight 2 compensates for counting only the positive half of the spectrum;
% DC and the Nyquist bin (even L2) have no mirror bin and are counted once
bin_weights = 2 * ones(1, length(freq_bins));
bin_weights(freq_bins == 0 | 2*freq_bins == L2) = 1;

% In-band energy matrix: weighted sum of X(:,k)*X(:,k)' over the band bins;
% the imaginary parts cancel with the mirrored bins, so only the real part is kept
X = fft(x, L2, 2); % DFT of each channel
Bf = (X(:, freq_indexes) .* bin_weights) * X(:, freq_indexes)';
B = real(Bf);
B = (B + B') / 2; % Remove the rounding asymmetry

% Total energy matrix (covariance of the raw data)
C = x * x';
C = (C + C') / 2; % Remove the rounding asymmetry

if legacy % eig(B, C, 'chol') without regularization, as before 2026
    [V, D] = eig(B, C, 'chol'); % Generalized eigenvectors, normalized to V'*C*V = I
    [~, II] = sort(diag(D), 'descend'); % Most band-concentrated component first
    W = V(:, II)'; % Extraction matrix
    % Deterministic signs: the entry of largest magnitude of each row of W is positive
    [~, imax] = max(abs(W), [], 2);
    W = W .* sign(W(sub2ind(size(W), (1:size(W, 1))', imax)));
    A = pinv(W); % Mixing matrix (pseudo-inverse of the extraction matrix)
    y = real(W * x); % Extract spectral components
    return
end

% Generalized eigenvectors of (B, C) as rows, by descending eigenvalue
% (proportional to the in-band energy fraction); C is floored at
% sqrt(eps)*lmax if it is not positive definite
W = gevd_spd(B, C, true); % deterministic signs
A = pinv(W); % Mixing matrix (pseudo-inverse of the extraction matrix)

y = W * x; % Spectral components, ranked by in-band energy fraction
end
