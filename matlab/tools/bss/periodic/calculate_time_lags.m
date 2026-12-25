function [T0, T1] = calculate_time_lags(peaks, phase)
% calculate_time_lags - Phase-matched time lags of pseudo-periodic component
%   analysis (PiCA) from the R-peaks and the ECG phase.
%
%   For every sample t, the lagged sample T1(t) is the sample of the next
%   beat with the closest ECG phase (circular phase distance), searched in
%   the window t + min(RR) ... t + max(RR) (RR: the RR intervals of peaks,
%   in samples), which contains the sample of equal phase of the next beat
%   for any RR interval of the record and never t itself or the previous
%   beats (see find_in_phase_samples, which performs the search). The pairs
%   (T0, T1) define the time-varying lag of the PiCA lagged covariance
%   x(:, T0)*x(:, T1)', which compares each sample with the same cardiac
%   phase one beat later (Sameni et al. 2008).
%
% Syntax:
%   [T0, T1] = calculate_time_lags(peaks, phase)
%
% Inputs:
%   peaks: R-peak impulse train (vector as long as the signal, nonzero at
%       the R-peaks), with at least two peaks. Any orientation.
%   phase: ECG phase of every sample, in radians (vector at least as long
%       as peaks; see phase_calculator). Any orientation.
%
% Outputs:
%   T0: Reference samples 1, ..., NN (1 x NN), NN = length(peaks) - prd -
%       wlen (prd: rounded mean RR interval, wlen = max(RR) - min(RR), in
%       samples).
%   T1: Samples of the next beat with the phase closest to that of T0
%       (NN x 1); T1 - T0' is between min(RR) and max(RR) samples.
%
% Notes:
%   Up to 2025 the window was t + prd - wlen ... t + prd + wlen, compared
%      the phases by their absolute (not circular) difference, and was not
%      clipped: the pairs are unchanged when that window matched the next beat
%      (e.g. regular rhythms), except at samples of phase close to pi, which
%      may now match a sample of phase near -pi one sample later; when wlen >
%      prd (e.g. a missed R-peak) the function errored, and when wlen = prd it
%      returned T1(t) = t.
%   pica computes its lags with synchronous_phase_samples (beat-to-beat
%      linear time scaling from the R-peaks alone).
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel
%       electrocardiogram decomposition using periodic component analysis. IEEE
%       Transactions on Biomedical Engineering, 55(8):1935-1940, Aug. 2008,
%       doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version CalculateTimeLags
%   2026: Lag search shared with find_in_phase_samples: window t + min(RR)
%       ... t + max(RR) and circular phase distance (the window t + prd -
%       wlen ... t + prd + wlen contained t itself when wlen >= prd, e.g.
%       one missed or false R-peak, giving zero lags or an error)
%   2026: Lags restricted to the next phase cycle by find_in_phase_samples:
%       when max(RR) >= 2*min(RR) (e.g. a missed R-peak) the window also
%       held the beat after next, whose sample was paired whenever its phase
%       was closer.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Closest phase in the next beat (shared PiCA lag search); T1 as a column
[T0, T1] = find_in_phase_samples(peaks, phase);
T1 = T1(:);
