function [P, Q, R, S, T] = ecg_waves_soi_crr(ecg, rpeaks, r_referenced)
% ecg_waves_soi_crr - Approximate onsets, peaks and offsets of the P, Q, R, S and T waves of every
%   beat from the RR intervals, with the Q wave bounded by its zero crossings (segments of interest
%   for the Gaussian wave fits).
%
%   'Corrected RR-interval based' variant of ecg_waves_soi_rr. Each wave is
%   searched in a fixed fraction of the local RR interval (the interval
%   before the beat for P and Q, the interval after it for S and T), which
%   scales the windows with the heart rate. The Q wave is refined with the
%   signal itself: its peak is the minimum of [R - 0.1 RR, R], and its onset
%   and offset are the samples closest to zero (the baseline crossings)
%   before and after that minimum. For the other waves the peak is the
%   extremum of the segment (P: largest absolute value, since the P wave may
%   be inverted or biphasic; S: minimum; T: maximum) and the bounds are the
%   segment ends:
%       P: [R - 0.4 RR, R - 0.1 RR]       S: [R + 0.02 RR, R + 0.15 RR]
%       T: [R + 0.15 RR, R + 0.6 RR]      R: [Q offset, R-peak, S onset]
%   The first and last beats use the median RR interval on their open side.
%   The points are coarse initial segments of interest (e.g. for the
%   Gaussian wave fits of the Cramer-Rao bound study below), not a
%   delineation. The ECG is assumed baseline-corrected, since the Q bounds
%   are zero crossings.
%
% Syntax:
%   [P, Q, R, S, T] = ecg_waves_soi_crr(ecg, rpeaks, r_referenced)
%
% Inputs:
%   ecg: Single-channel ECG (vector, any orientation; any unit), baseline-corrected.
%   rpeaks: R-peak sample indexes (1-based), or a binary vector of the ECG length with
%       ones at the R-peaks.
%   r_referenced: If true, the outputs are sample offsets relative to the
%       R-peak of each beat; if false, sample indexes (1-based) of the ECG.
%
% Outputs:
%   P, Q, R, S, T: N x 3 matrices (N R-peaks, samples): the onset (column 1),
%       peak (column 2) and offset (column 3) of the P, Q, R, S and T waves of
%       each beat. Points outside the record, or of beats too close to its
%       ends, are NaN.
%
% Example:
%   % Segments of interest of a baseline-corrected ECG with R-peaks rpk;
%   % mark the T-wave peaks.
%   [P, Q, R, S, T] = ecg_waves_soi_crr(ecg, rpk, false);
%   tp = T(~isnan(T(:, 2)), 2);
%   plot(ecg); hold on; plot(tp, ecg(tp), 'ro');
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions
%   on Signal Processing 70 (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from ecgWavesSoI_cRR (ecgWavesSoI_cRR remains as a
%       deprecated wrapper). The Q offset is the sample closest to zero (it
%       was the next sample). Segments that start before or end after the
%       record give NaN (they stopped the function with an indexing error).
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if length(rpeaks) == length(ecg)
    rpeaks = find(rpeaks);
end
ecg = ecg(:);
rpeaks = rpeaks(:);
len = length(ecg);
RR = diff(rpeaks);
RR = [median(RR); RR; median(RR)]; % RR(i): before beat i; RR(i + 1): after it
P = nan(length(rpeaks), 3);
Q = nan(length(rpeaks), 3);
R = nan(length(rpeaks), 3);
S = nan(length(rpeaks), 3);
T = nan(length(rpeaks), 3);

for i = 1 : length(rpeaks)
    % P wave: window in the preceding RR interval; skipped if it starts before the record
    P(i, 1) = rpeaks(i) - floor(0.4 * RR(i));
    P(i, 3) = rpeaks(i) - floor(0.1 * RR(i));
    if P(i, 1) > 0
        [~, I] = max(abs(ecg(P(i, 1) : P(i, 3))));
        P(i, 2) = I + P(i, 1) - 1;
    end
    % Q wave: minimum before the R-peak, bounded by the samples closest to zero
    q_start = rpeaks(i) - floor(0.1 * RR(i));
    if q_start > 0
        [~, I] = min(ecg(q_start : rpeaks(i)));
        Q(i, 2) = I + q_start - 1;
        [~, I] = min(abs(ecg(Q(i, 2) : rpeaks(i))));
        Q(i, 3) = I + Q(i, 2) - 1;
        [~, I] = min(abs(ecg(q_start : Q(i, 2))));
        Q(i, 1) = I + q_start - 1;
    end
    % S wave: minimum shortly after the R-peak; skipped if the window ends after the record
    S(i, 1) = rpeaks(i) + floor(0.02 * RR(i + 1));
    S(i, 3) = rpeaks(i) + floor(0.15 * RR(i + 1));
    if S(i, 3) <= len
        [~, I] = min(ecg(S(i, 1) : S(i, 3)));
        S(i, 2) = I + S(i, 1) - 1;
    end
    % R wave: from the Q offset to the S onset
    R(i, :) = [Q(i, 3), rpeaks(i), S(i, 1)];
    % T wave: maximum in the following RR interval (upright T assumed)
    T(i, 1) = rpeaks(i) + floor(0.15 * RR(i + 1));
    T(i, 3) = rpeaks(i) + floor(0.6 * RR(i + 1));
    if T(i, 3) <= len
        [~, I] = max(ecg(T(i, 1) : T(i, 3)));
        T(i, 2) = I + T(i, 1) - 1;
    end
end

% Window bounds outside the record are NaN (their peaks were not searched)
P(P < 1 | P > len) = nan;
Q(Q < 1 | Q > len) = nan;
R(R < 1 | R > len) = nan;
S(S < 1 | S > len) = nan;
T(T < 1 | T > len) = nan;

if r_referenced
    P = P - rpeaks;
    Q = Q - rpeaks;
    R = R - rpeaks;
    S = S - rpeaks;
    T = T - rpeaks;
end
end
