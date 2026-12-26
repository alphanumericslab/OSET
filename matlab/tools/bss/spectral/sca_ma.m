function [y, W, A] = sca_ma(x, f0, bw, order, varargin)
% sca_ma - Spectral component analysis (SCA) with a multi-stage moving-average (MA) bandpass filter.
%   Extracts and ranks the linear mixtures of multichannel data that have
%   the largest fraction of their energy in a given frequency band.
%
%   SCA looks for the spatial filters w that maximize the Rayleigh
%   quotient (w'*B*w) / (w'*C*w), the ratio of the in-band energy to the
%   total energy of the component w'*x. B = xf*xf' is the covariance of the
%   band-pass filtered data xf and C = x*x' the covariance of the raw data.
%   The bandpass filter is bp_filter_complex_ma: the channels are shifted
%   by -f0 and +f0 to baseband (complex exponentials), low-pass filtered by
%   order cascaded moving averages of length round(2/bw) samples run
%   alternately forward and backward, shifted back and summed (real part),
%   which gives a band of width about bw centered on f0. The maximizers of
%   the quotient are the generalized eigenvectors of the pair (B, C): the
%   rows of W, sorted by decreasing generalized eigenvalue, so the first
%   component is the most band-concentrated and the last the least. The
%   components y = W*x are mutually uncorrelated with unit energy
%   (W*C*W' = I, i.e. the sum of squares of each row of y is 1), and A
%   maps them back to the channels (x = A*y). Keeping the first rows of y
%   and A gives a band-specific subspace, e.g. to extract a rhythm such as
%   the EEG alpha band or to isolate (and remove) narrow-band interference
%   from multichannel recordings. The data are used as given (no mean
%   removal). sca_dft and sca_bp (default method) use an ideal DFT-domain
%   band instead; the MA filter is cheap and has no ringing (its impulse
%   response is non-negative), at the cost of a smooth band edge.
%
% Syntax:
%   [y, W, A] = sca_ma(x, f0, bw, order)
%   [y, W, A] = sca_ma(x, f0, bw, order, legacy)
%
% Inputs:
%   x: Input data (channels x samples; any amplitude unit, the same for all
%       channels).
%   f0: Center frequency of the band, normalized by the sampling frequency
%       (f/fs).
%   bw: Bandwidth of the band, normalized by the sampling frequency (f/fs);
%       sets the MA length round(2/bw) samples.
%   order: Number of MA stages (positive integer); a higher order lowers
%       the sidelobes (better stopband rejection). Even orders are
%       zero-phase; odd orders have the phase lag of one MA stage.
%   legacy (optional): true to solve the generalized eigenvalue problem
%       with eig(B, C, 'chol') without regularization, as before 2026,
%       with the same deterministic signs. Default ([] or false): gevd_spd
%       (see Notes).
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
%   spectral_component_analysis_ma is an alias of sca_ma (same arguments).
%
% Example:
%   % A 10 Hz (alpha-like) rhythm mixed with noise and a slow drift in 4 channels
%   fs = 250; t = (0 : 10*fs - 1) / fs;
%   s = [sin(2*pi*10*t); randn(size(t)); cumsum(randn(size(t)))/50];
%   x = randn(4, 3) * s + 0.1 * randn(4, length(t));
%   [y, W, A] = sca_ma(x, 10/fs, 4/fs, 4); % 10 +/- 2 Hz, 4 MA stages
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
%   2023: Renamed from deprecated version SCA2.
%   2026: Renamed sca_ma (spectral_component_analysis_ma remains as an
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

% Optional input legacy (5th); [] selects the default
if nargin > 4 && ~isempty(varargin{1})
    legacy = varargin{1};
    if ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
        error('sca_ma:legacy', 'legacy must be a logical scalar.');
    end
else
    legacy = false;
end

% In-band part of every channel: multi-stage MA bandpass filter around f0
% (same filter for all channels, so the spatial structure of the band is preserved)
x_filtered = bp_filter_complex_ma(x, f0, bw, order);

% In-band (B) and total (C) energy matrices; the generalized Rayleigh
% quotient w'*B*w / w'*C*w is the in-band energy fraction of w'*x
B = x_filtered * x_filtered';

% Covariance of the original data
C = x * x';

% Remove the rounding asymmetry of the products before the symmetric solver
C = (C + C') / 2;
B = (B + B') / 2;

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

% Generalized eigenvectors of (B, C) as rows, by descending eigenvalue (in-band
% energy fraction); C is floored at sqrt(eps)*lmax if it is not positive definite
W = gevd_spd(B, C, true); % deterministic signs
A = pinv(W); % Mixing matrix (pseudo-inverse of the extraction matrix)

y = W * x; % Spectral components, ranked by in-band energy fraction
end
