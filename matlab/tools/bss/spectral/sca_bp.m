function [y, W, A] = sca_bp(x, fl, fu, varargin)
% sca_bp - Spectral component analysis (SCA) with time-domain bandpass filtering.
%   Extracts and ranks the linear mixtures of multichannel data that have
%   the largest fraction of their energy in a given frequency band.
%
%   SCA looks for the spatial filters w that maximize the Rayleigh
%   quotient (w'*B*w) / (w'*C*w), the ratio of the in-band energy to the
%   total energy of the component w'*x. B = xf*xf' is the covariance of
%   the data band-pass filtered to [fl, fu] (xf) and C = x*x' the covariance
%   of the raw data. The maximizers are the generalized eigenvectors of the
%   pair (B, C): the rows of W, sorted by decreasing generalized eigenvalue,
%   so the first component is the most band-concentrated and the last the
%   least. The components y = W*x are mutually uncorrelated with unit energy
%   (W*C*W' = I, i.e. the sum of squares of each row of y is 1), and A
%   maps them back to the channels (x = A*y). Keeping the first rows of y
%   and A gives a band-specific subspace, e.g. to extract a rhythm such as
%   the EEG alpha band or to isolate (and remove) narrow-band interference
%   from multichannel recordings. The data are used as given (no mean
%   removal): remove the mean or the baseline beforehand if needed.
%   sca_dft computes B directly from the DFT bins of the band and sca_ma
%   with a multi-stage moving-average bandpass filter.
%
% Syntax:
%   [y, W, A] = sca_bp(x, fl, fu)
%   [y, W, A] = sca_bp(x, fl, fu, method)
%   [y, W, A] = sca_bp(x, fl, fu, method, legacy)
%
% Inputs:
%   x: Input data (channels x samples; any amplitude unit, the same for all
%       channels).
%   fl: Lower edge of the band, normalized by the sampling frequency
%       (f/fs, between 0 and 0.5).
%   fu: Upper edge of the band, normalized by the sampling frequency
%       (fl <= fu <= 0.5).
%   method (optional): Bandpass filter. 'DFT_FILTER' (default, [] also
%       selects it): ideal (zero-phase) DFT-domain filter bp_filter_dft;
%       'DESIGN_FILTER': 80th-order filter designed with fdesign.bandpass
%       (cutoffs fl and fu, 50 dB stopband attenuation, 0.5 dB passband
%       ripple, fs = 1), applied causally along the samples.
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
% Requirements:
%   Signal Processing Toolbox, optional (fdesign, design): only for method 'DESIGN_FILTER'
%
% Notes:
%   Depending on the frequency specifications, the filter design may fail
%      or be inaccurate when method = 'DESIGN_FILTER'.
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
%   spectral_component_analysis_bp is an alias of sca_bp (same arguments).
%
% Example:
%   % A 10 Hz (alpha-like) rhythm mixed with noise and a slow drift in 4 channels
%   fs = 250; t = (0 : 10*fs - 1) / fs;
%   s = [sin(2*pi*10*t); randn(size(t)); cumsum(randn(size(t)))/50];
%   x = randn(4, 3) * s + 0.1 * randn(4, length(t));
%   [y, W, A] = sca_bp(x, 8/fs, 12/fs);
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
%   2023: Renamed from deprecated version SCAmodified. Corrected a frequency binning bug.
%   2026: Renamed sca_bp (spectral_component_analysis_bp remains as an
%       alias). Generalized eigenvalue decomposition by the shared gevd_spd
%       (C regularized when it is not positive definite; results unchanged
%       otherwise); new input legacy (the
%       previous eig(B, C, 'chol')).
%   2026: Deterministic signs of the components (the entry of largest
%       magnitude of each row of W is positive, also with legacy = true),
%       so that MATLAB and Python give identical results.
%   2026: Python's 'DESIGN_FILTER' error names the Signal Processing Toolbox
%       (was DSP System Toolbox), as the Requirements here; code unchanged.
%   2026 (v5.1.0): The error for an undefined filtering method has an identifier
%       (sca_bp:method).
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional inputs: legacy (5th) and method (4th); [] selects the default
if nargin > 4 && ~isempty(varargin{2})
    legacy = varargin{2};
    if ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
        error('sca_bp:legacy', 'legacy must be a logical scalar.');
    end
else
    legacy = false;
end

if nargin > 3 && ~isempty(varargin{1})
    method = varargin{1};
else
    method = 'DFT_FILTER';
end

% In-band part of every channel (same filter for all channels, so the
% spatial structure of the band is preserved)
switch method
    case 'DFT_FILTER'
        x_filtered = bp_filter_dft(x, fl, fu); % Ideal (zero-phase) DFT-domain bandpass filter
    case 'DESIGN_FILTER'
        h = fdesign.bandpass('N,Fc1,Fc2,Ast1,Ap,Ast2', 80, fl, fu, 50, 0.5, 50, 1); % Order 80; last argument fs = 1, so fl, fu are in units of fs
        Hd = design(h);
        hdf1 = convert(Hd,'df1'); % Convert the filter to direct form I
        x_filtered = filter(hdf1, x, 2); % Causal filtering along the samples (dimension 2)
    otherwise
        error('sca_bp:method', 'Undefined filtering method');
end

% In-band (B) and total (C) energy matrices; the generalized Rayleigh
% quotient w'*B*w / w'*C*w is the in-band energy fraction of w'*x
B = x_filtered * x_filtered'; % Covariance of the filtered data
C = x * x'; % Covariance of the original data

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
