function [A, AA, B] = pica_matrices_double_peaks(x, peaks, peaks2, legacy)
% pica_matrices_double_peaks - Covariance and phase-matched lagged covariance
%   matrices of pseudo-periodic component analysis (PiCA) for two R-peak
%   sequences.
%
%   The lagged covariance matrices of two rhythms (e.g. the maternal and
%   fetal R-peaks of an abdominal ECG recording) are computed as in
%   pica_matrices: each sample t is paired with the sample of the next beat
%   with the closest ECG phase of that rhythm (circular phase distance),
%   searched in the window t + min(RR) ... t + max(RR) of the RR intervals
%   of that rhythm (in samples), which never contains t itself
%   (find_in_phase_samples, the lag search shared by the PiCA functions),
%   and each matrix is averaged over the reference samples of its rhythm
%   (sample estimates of the expectations of the PiCA definition). The
%   generalized eigenvalue decomposition of (A - AA, B) ranks the
%   components by their periodicity at the first rhythm minus that at the
%   second one, and that of (A, AA) by their ratio (pica modes 1 and 2;
%   Sameni et al. 2008).
%
% Syntax:
%   [A, AA, B] = pica_matrices_double_peaks(x, peaks, peaks2)
%   [A, AA, B] = pica_matrices_double_peaks(x, peaks, peaks2, legacy)
%
% Inputs:
%   x: Input signals (channels x samples); a single channel may be a row
%       or a column vector.
%   peaks: R-peak impulse train of the first sequence (vector as long as
%       the signal, nonzero at the R-peaks), with at least two peaks. Any
%       orientation.
%   peaks2: R-peak impulse train of the second sequence (same format).
%   legacy (optional): true to return the sums over the reference samples
%       (not divided by NN1 and NN2), as before 2026. Default ([] or
%       false): the sample averages.
%
% Outputs:
%   A: Symmetrized lagged covariance of the first sequence (channels x
%       channels), averaged over its NN1 reference samples; in squared
%       units of x.
%   AA: Symmetrized lagged covariance of the second sequence (channels x
%       channels), averaged over its own NN2 reference samples; in squared
%       units of x.
%   B: Symmetrized covariance on the reference samples of the first
%       sequence (channels x channels), averaged over the NN1 samples; in
%       squared units of x.
%
% Notes:
%   A and B are the outputs of pica_matrices(x, peaks, legacy). Each
%      sequence has its own reference samples T0 = 1, ..., NN with NN =
%      length(peaks) - prd - wlen of that sequence (prd: rounded mean RR
%      interval, wlen = max(RR) - min(RR), in samples): NN1 for peaks, NN2
%      for peaks2. A and B are divided by NN1 and AA by NN2 (not demeaned;
%      zero matrices when there is no reference sample), so that A - AA
%      (pica mode 1) compares the two averaged periodicities. With legacy =
%      true they are the sums, A and B NN1 times and AA NN2 times larger:
%      A - AA then weighted the two rhythms by NN1 and NN2, while the
%      generalized eigenvectors of (A, AA) (pica mode 2) and of (A, B) are
%      the same either way.
%   Up to 2025 the window was t + prd - wlen ... t + prd + wlen, with an
%      absolute (not circular) phase difference: for a sequence whose RR
%      range was not smaller than its mean RR (wlen >= prd, e.g. a missed or
%      a false R-peak) the window of every sample contained the sample
%      itself, so that in general its lagged covariance equaled the
%      covariance on the same samples; the matrices are otherwise unchanged
%      (see pica_matrices).
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel
%       electrocardiogram decomposition using periodic component analysis. IEEE
%       Transactions on Biomedical Engineering, 55(8):1935-1940, Aug. 2008,
%       doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version PiCAMatrixes
%   2026: The lagged sample is counted from the clipped start of the search
%       window (it was counted as if the window were not clipped, which
%       moved the lagged sample of the first samples back, down to sample 1,
%       when the RR range exceeds the mean RR)
%   2026: Lag search shared with find_in_phase_samples: window t + min(RR)
%       ... t + max(RR) and circular phase distance (the window t + prd -
%       wlen ... t + prd + wlen contained t itself when wlen >= prd, e.g.
%       one missed or false R-peak, so that the lagged covariance of that
%       sequence equaled its covariance)
%   2026: Lags restricted to the next phase cycle by find_in_phase_samples:
%       when max(RR) >= 2*min(RR) (e.g. a missed R-peak) the window also
%       held the beat after next, whose sample was paired whenever its phase
%       was closer. A single-channel x may be a column vector (it raised an
%       indexing error).
%   2026: A and B are averages over the NN1 reference samples of the first
%       sequence and AA over the NN2 samples of the second (they were the
%       sums over different sample counts); new input legacy returns the
%       sums
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(legacy)
    legacy = false;
elseif ~(isscalar(legacy) && (islogical(legacy) || isnumeric(legacy)))
    error('pica_matrices_double_peaks:legacy', 'legacy must be a logical scalar.');
end

% A single channel may be given as a row or a column vector
if isvector(x)
    x = x(:).';
end

% ECG phase of every sample for each R-peak sequence
[phase, ~] = phase_calculator(peaks);
[phase2, ~] = phase_calculator(peaks2);

% First sequence: closest phase in the next beat (shared PiCA lag search),
% lagged covariance and covariance on the same samples
[T0, T1] = find_in_phase_samples(peaks, phase);
A = x(:, T0) * x(:, T1)';
B = x(:, T0) * x(:, T0)';
A = (A + A') / 2; % symmetric part (lagged products are not symmetric)
B = (B + B') / 2;
NN1 = numel(T0); % reference samples of the first sequence

% Second sequence: same search with its own RR intervals and phase
[T0, T1] = find_in_phase_samples(peaks2, phase2);
AA = x(:, T0) * x(:, T1)';
AA = (AA + AA') / 2; % symmetric part
NN2 = numel(T0); % reference samples of the second sequence

% Sample averages over the reference samples of each sequence (legacy: the
% sums); zero matrices when there is no reference sample
if ~legacy
    A = A / max(NN1, 1);
    B = B / max(NN1, 1);
    AA = AA / max(NN2, 1);
end
