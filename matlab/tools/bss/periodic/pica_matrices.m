function [A, B] = pica_matrices(x, peaks, legacy)
% pica_matrices - Covariance and phase-matched lagged covariance matrices of
%   pseudo-periodic component analysis (PiCA).
%
%   The ECG phase of every sample is computed from the R-peaks
%   (phase_calculator). Each sample t is then paired with the sample T1(t)
%   of the next beat with the closest phase (circular phase distance),
%   searched in the window t + min(RR) ... t + max(RR) (RR: the RR intervals
%   of peaks, in samples), which contains the sample of equal phase of the
%   next beat and never t itself or the previous beats (find_in_phase_samples,
%   the lag search shared by the PiCA functions). The lagged covariance A
%   compares the signals with themselves one beat later at the same cardiac
%   phase, and B is their covariance on the same samples, both averaged
%   over these samples (sample estimates of the expectations of the PiCA
%   definition); the generalized eigenvectors of (A, B) are the PiCA
%   separating vectors, ranked from the most to the least periodic by
%   descending eigenvalue (Sameni et al. 2008).
%
% Syntax:
%   [A, B] = pica_matrices(x, peaks)
%   [A, B] = pica_matrices(x, peaks, legacy)
%
% Inputs:
%   x: Input signals (channels x samples); a single channel may be a row
%       or a column vector.
%   peaks: R-peak impulse train (vector as long as the signal, nonzero at
%       the R-peaks), with at least two peaks. Any orientation.
%   legacy (optional): true to return the sums over the reference samples
%       (not divided by NN), as before 2026. Default ([] or false): the
%       sample averages.
%
% Outputs:
%   A: Symmetrized lagged covariance x(:, T0)*x(:, T1)'/NN (channels x
%       channels), each sample with its phase-matched sample one beat
%       later; in squared units of x.
%   B: Symmetrized covariance x(:, T0)*x(:, T0)'/NN (channels x channels),
%       in squared units of x.
%
% Notes:
%   T0 = 1, ..., NN with NN = length(peaks) - prd - wlen (prd: rounded mean
%      RR interval, wlen = max(RR) - min(RR), in samples). Both matrices are
%      averages over the NN reference samples (not demeaned); with no
%      reference sample (NN <= 0) they are zero. With legacy = true they are
%      the sums (NN times larger). The generalized eigenvectors of (A, B)
%      are the same either way; the scale of the eigenvectors normalized to
%      w'*B*w = 1 differs by sqrt(NN).
%   Up to 2025 the window was t + prd - wlen ... t + prd + wlen, clipped to
%      the record, and the phases were compared by their absolute (not
%      circular) difference. The matrices are unchanged when that window
%      matched the next beat (e.g. regular rhythms), except for the samples
%      of phase close to pi, which may now be paired one sample later. When
%      wlen >= prd (one missed or false R-peak suffices) the window of every
%      sample t contained t itself, so that in general T1(t) = t and A was
%      equal to B (no beat-to-beat lag).
%   pica builds its matrices with the lags of synchronous_phase_samples
%      (beat-to-beat linear time scaling from the R-peaks alone, on the
%      samples from the first to the second-to-last R-peak); since the
%      phase of phase_calculator is linear between R-peaks, the pairs are
%      nearly the same, but the matrices differ slightly.
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel
%       electrocardiogram decomposition using periodic component analysis. IEEE
%       Transactions on Biomedical Engineering, 55(8):1935-1940, Aug. 2008,
%       doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version PiCAMatrixes1
%   2026: The lagged sample is counted from the clipped start of the search
%       window (it was counted as if the window were not clipped, which
%       moved the lagged sample of the first samples back, down to sample 1,
%       when the RR range exceeds the mean RR)
%   2026: Lag search shared with find_in_phase_samples: window t + min(RR)
%       ... t + max(RR) and circular phase distance (the window t + prd -
%       wlen ... t + prd + wlen contained t itself when wlen >= prd, e.g.
%       one missed or false R-peak, so that A equaled B)
%   2026: Lags restricted to the next phase cycle by find_in_phase_samples:
%       when max(RR) >= 2*min(RR) (e.g. a missed R-peak) the window also
%       held the beat after next, whose sample was paired whenever its phase
%       was closer. A single-channel x may be a column vector (it raised an
%       indexing error).
%   2026: A and B are averages over the NN reference samples (they were the
%       sums); new input legacy returns the sums
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(legacy)
    legacy = false;
elseif ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
    error('pica_matrices:legacy', 'legacy must be a logical scalar.');
end

% A single channel may be given as a row or a column vector
if isvector(x)
    x = x(:).';
end

% ECG phase of every sample from the R-peaks
[phase, ~] = phase_calculator(peaks);

% Closest phase in the next beat (shared PiCA lag search)
[T0, T1] = find_in_phase_samples(peaks, phase);

% Lagged covariance and covariance on the same samples
A = x(:, T0) * x(:, T1)';
B = x(:, T0) * x(:, T0)';
A = (A + A') / 2; % symmetric part (lagged products are not symmetric)
B = (B + B') / 2;

% Sample averages over the NN reference samples (legacy: the sums)
if ~legacy
    NN = max(numel(T0), 1); % zero matrices when there is no reference sample
    A = A / NN;
    B = B / NN;
end
