function [y, W, A] = pica(x, peaks1, varargin)
% pica - Pseudo-periodic component analysis (PiCA): linear decomposition of
%   multichannel data into components ranked by their beat-to-beat
%   periodicity.
%
%   Samples of equal cardiac phase in consecutive beats of a pseudo-periodic
%   source such as the ECG are similar. PiCA pairs every sample t with the
%   sample t + tau_t of the same phase in the next beat (a time-varying lag
%   that follows the RR intervals) and looks for the linear combinations
%   y = w'*x that are most periodic in this sense. The periodicity of a
%   component is measured by the Rayleigh quotient
%      p(w) = w'*A1*w / (w'*B*w),
%   with A1 the symmetrized lagged covariance, the average of
%   x(t)*x(t + tau_t)' over the reference samples t, and B the covariance,
%   the average of x(t)*x(t)' over the same samples; minimizing the
%   normalized beat-to-beat difference E{[y(t + tau_t) - y(t)]^2}/E{y(t)^2}
%   is equivalent to maximizing p(w) when y has the same power at t and at
%   t + tau_t. The stationary points of p are the
%   generalized eigenvectors of (A1, B), so PiCA reduces to a generalized
%   eigenvalue decomposition, and the components are ranked by descending
%   generalized eigenvalue: from the most to the least periodic. With a
%   second R-peak train (e.g. fetal and maternal R-peaks of an abdominal
%   recording), the lagged covariance A2 of the second rhythm ranks the
%   components by their periodicity at the first rhythm relative to the
%   second one (modes 1 and 2).
%
% Syntax:
%   [y, W, A] = pica(x, peaks1)
%   [y, W, A] = pica(x, peaks1, peaks2)
%   [y, W, A] = pica(x, peaks1, peaks2, mode)
%   [y, W, A] = pica(x, peaks1, peaks2, mode, legacy)
%
% Inputs:
%   x: Input data array (channels x samples). It should be zero-mean
%       (e.g. baseline-removed ECG); the channel means are not removed.
%   peaks1: R-peak impulse train of the first (desired) rhythm (vector as
%       long as the signal, nonzero at the R-peaks), with at least three
%       peaks.
%   peaks2 (optional): R-peak impulse train of the second rhythm (same
%       format). Default ([]): none.
%   mode (optional): Matrix pair of the generalized eigenvalue
%       decomposition and ranking of the components:
%        0: (A1, B), ranked by periodicity at the peaks1 rhythm. Default
%           when peaks2 is not given.
%        1: (A1 - A2, B), ranked by the difference of the periodicities at
%           the peaks1 and peaks2 rhythms. Default when peaks2 is given.
%        2: (A1, A2), ranked by the ratio of the periodicities at the peaks1
%           and peaks2 rhythms, blending from similarity with peaks1 to
%           similarity with peaks2 (see Notes).
%       Modes 1 and 2 require peaks2.
%   legacy (optional): true to run the implementation before 2026 (sums
%       instead of averages, eig without regularization; see Notes).
%       Default ([] or false): the current implementation.
%
% Outputs:
%   y: Components (channels x samples), y = W*x, ranked from the most to
%       the least similar to the peaks1 rhythm (relative to the peaks2
%       rhythm in modes 1 and 2); each with w'*B*w = 1, i.e. unit mean
%       power over the reference samples of peaks1 (y dimensionless, W in
%       inverse units of x).
%   W: Decomposition (separation) matrix (channels x channels), one
%       separating vector per row.
%   A: Mixing matrix (channels x channels), the pseudo-inverse of W; its
%       columns are the spatial maps of the components.
%
% Notes:
%   Phase-matched lags: [T0, T1] = synchronous_phase_samples(peaks) (R-peaks
%      only): a sample t between the R-peaks R(k) and R(k+1) is mapped to
%      T1 = R(k+1) + round((t - R(k))*RR(k+1)/RR(k)), i.e. beat k is
%      linearly time-scaled onto beat k+1. T0 runs from the first to the
%      second-to-last R-peak.
%   Matrices: A1 = x(:, T0)*x(:, T1)'/NN1 for peaks1, A2 the same for
%      peaks2 divided by its own number of reference samples NN2, and B =
%      x(:, T0)*x(:, T0)'/NN1 on the T0 samples of peaks1, all symmetrized
%      (NN1, NN2: the numbers of T0 samples of the two rhythms; squared
%      units of x). As sample averages they estimate the expectations of
%      the PiCA definition, so that A1 - A2 (mode 1) compares the averaged
%      periodicities of the two rhythms; the components have unit mean
%      power (w'*B*w = 1) whatever the record length.
%   The generalized eigenvalue decomposition is gevd_spd, with the
%      components sorted by descending eigenvalue and normalized to
%      W*M2*W' = I (M2: the second matrix of the pair). gevd_spd regularizes
%      the second matrix when its smallest eigenvalue is <= sqrt(eps)*lmax
%      (lmax: its largest eigenvalue): those eigenvalues are raised to
%      sqrt(eps)*lmax. B is positive definite in practice, so modes 0 and 1
%      are not affected; A2 (mode 2) is in general indefinite (a lagged
%      covariance), and its directions below the floor are raised to it.
%      With linearly dependent channels, the components in the common null
%      space of the two matrices are undefined (0/0).
%   Mode 2 ranking: the eigenvalues are the ratios w'*A1*w / w'*A2*w of the
%      peaks1 and peaks2 periodicities. The components with no positive
%      periodicity at the peaks2 rhythm (the regularized directions of A2,
%      where w'*A2*w = sqrt(eps)*lmax) come first, ordered by their peaks1
%      periodicity (their eigenvalues are of the order of
%      w'*A1*w/(sqrt(eps)*lmax)); then the rest, by the ratio (those with a
%      negative peaks1 periodicity in the regularized directions come last).
%      Each component is then rescaled to w'*B*w = 1 (as in modes 0 and 1),
%      so the regularized directions do not get large amplitudes.
%   Signs are deterministic: the entry of largest magnitude of each row of
%      W is positive.
%   legacy = true runs the implementation before 2026: the matrices are
%      the sums over the reference samples (A1 and B NN1 times, A2 NN2
%      times larger), followed by eig(A1, B, 'chol'),
%      eig(A1 - A2, B, 'chol') or eig(A1, A2, 'chol') without
%      regularization, followed by the same sign rule; in mode 2, when A2 is
%      not positive definite, eig silently uses the QZ algorithm
%      (eigenvalues of both signs or complex, sorted by value or by
%      magnitude, W possibly complex with its rows multiplied by the phase
%      of their largest entry, y = real(W*x)), and the components are not
%      rescaled. Mode 0 (when B is positive definite) gives the same
%      components up to the scale: y and W are sqrt(NN1) times smaller with
%      legacy, the mixing matrix sqrt(NN1) times larger. Mode 1 with legacy
%      weights the two rhythms by NN1 and NN2 (A1 - A2*NN1/NN2 relative to
%      the averages), so its components change slightly when NN1 ~= NN2.
%   periodic_component_analysis is an alias of pica (same arguments).
%
% Example:
%   % Rank the components of a multichannel ECG x (channels x samples,
%   % baseline removed) by their periodicity at the R-peaks detected on
%   % one channel (fs: sampling frequency in Hz; expected heart rate about
%   % 1.2 Hz)
%   peaks = peak_det_local_search(x(1, :), 1.2/fs);
%   [y, W, A] = pica(x, peaks);
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel
%       electrocardiogram decomposition using periodic component analysis. IEEE
%       Transactions on Biomedical Engineering, 55(8):1935-1940, Aug. 2008,
%       doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version PiCA
%   2026: Renamed pica (periodic_component_analysis remains as an alias).
%       Deterministic signs of the components, so that MATLAB and Python
%       give identical results. Shared generalized eigenvalue decomposition
%       gevd_spd (regularized second matrix): mode 2 gives real eigenvalues
%       sorted in descending order and components with w'*B*w = 1; modes 0
%       and 1 unchanged. New input legacy (the implementation before 2026);
%       the deprecated PiCA calls pica with legacy = true.
%   2026: A1 and B are averages over the NN1 reference samples of peaks1
%       and A2 over the NN2 samples of peaks2 (they were the sums over
%       different sample counts): mode 1 compares the averaged
%       periodicities, modes 0 and 2 give the same components scaled to
%       unit mean power; legacy = true keeps the sums
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Default mode from the number of peak trains; an explicit mode overrides it
if nargin > 2 && ~isempty(varargin{1})
    peaks2 = varargin{1};
    flag = 1; % two-peak case
else
    peaks2 = [];
    flag = 0; % single-peak case
end

if nargin > 3 && ~isempty(varargin{2}) % mode
    flag = varargin{2};
end

if nargin > 4 && ~isempty(varargin{3})
    legacy = varargin{3};
    if ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
        error('pica:legacy', 'legacy must be a logical scalar.');
    end
else
    legacy = false;
end

if ~(isequal(flag, 0) || isequal(flag, 1) || isequal(flag, 2))
    error('pica:mode', 'Undefined mode (0, 1 or 2).');
end
if flag > 0 && isempty(peaks2)
    error('pica:peaks2', 'modes 1 and 2 require peaks2.');
end

% Phase-matched sample pairs of the first rhythm (beat k time-scaled onto beat
% k+1)
[T0, T1] = synchronous_phase_samples(peaks1);

% Lagged covariance of the first rhythm and covariance on the same samples
A = x(:, T0) * x(:, T1)';
B = x(:, T0) * x(:, T0)';
NN1 = numel(T0); % reference samples of the first rhythm

% Symmetric parts: only they enter the Rayleigh quotients
A = (A + A') / 2;
B = (B + B') / 2;

% Lagged covariance of the second rhythm (modes 1 and 2)
if flag > 0
    [T0, T1] = synchronous_phase_samples(peaks2);
    AA = x(:, T0) * x(:, T1)';
    AA = (AA + AA') / 2;
    NN2 = numel(T0); % reference samples of the second rhythm
end

% Implementation before 2026: sums over the reference samples, eig without
% regularization (QZ in mode 2 when AA is not positive definite)
if legacy
    if flag == 0 % Single peaks case
        [V, D] = eig(A, B, 'chol');
    elseif flag == 1 % Two peak sets case
        [V, D] = eig(A - AA, B, 'chol');
    else % Two peak sets case blending from similarity with the first to the second set
        [V, D] = eig(A, AA, 'chol'); % QZ algorithm if AA is not positive definite
    end
    [~, I] = sort(diag(D), 'descend'); % Sort eigenvalues in descending order
    W = V(:, I)'; % Extraction matrix
    % Deterministic signs (eigenvectors are defined up to a sign): the entry of
    % largest magnitude of each row of W is positive
    [~, imax] = max(abs(W), [], 2);
    W = W .* sign(W(sub2ind(size(W), (1:size(W, 1))', imax)));
    A = pinv(W); % Mixing matrix (pseudo-inverse of the extraction matrix)
    y = real(W * x); % Extract the components
    return
end

% Sample averages over the reference samples of each rhythm (estimates of the
% expectations of the PiCA definition)
A = A / max(NN1, 1);
B = B / max(NN1, 1);
if flag > 0
    AA = AA / max(NN2, 1);
end

% Generalized eigenvalue decomposition (descending eigenvalues, deterministic
% signs: the entry of largest magnitude of each row of W is positive); the rows
% of W are normalized to W*M2*W' = I for the second matrix M2 of the pair
if flag == 0 % Single peaks case
    W = gevd_spd(A, B, true);
elseif flag == 1 % Two peak sets case
    W = gevd_spd(A - AA, B, true);
else % Two peak sets case blending from similarity with the first to the second set
    W = gevd_spd(A, AA, true);
    % Rescale to w'*B*w = 1, as in modes 0 and 1 (W*AA*W' = I would give large
    % amplitudes in the directions where AA was raised to the floor)
    W = W ./ sqrt(sum((W * B) .* W, 2));
end

A = pinv(W); % Mixing matrix (pseudo-inverse of the extraction matrix)

y = W * x; % Extract the components by applying the extraction matrix to the input data
