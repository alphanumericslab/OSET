function [P, Q, R, S, T] = ecg_waves_soi_rr(ecg, rpeaks, r_referenced)
% ecg_waves_soi_rr - Approximate onsets, peaks and offsets of the P, Q, R, S
%   and T waves of every beat from the RR intervals.
%
%   'RR-interval based' segments of interest: a coarse, model-free first guess
%   of where each wave lies, used to initialise and bound the Gaussian wave fits
%   of the model-based ECG parameter estimation (Fattahi and Sameni 2022). Every
%   wave segment is a fixed fraction of the RR interval before (P, Q) or after
%   (S, T) the R-peak, so the segments stretch and shrink with the heart rate:
%       P: [R - 0.4 RR, R - 0.1 RR]       Q: [R - 0.1 RR, R - 0.025 RR]
%       S: [R + 0.04 RR, R + 0.15 RR]     T: [R + 0.15 RR, R + 0.6 RR]
%       R: [Q offset, R-peak, S onset]
%   The preceding RR sets the P and Q segments and the following RR the S and T
%   segments; the first and last beats use the median RR on their open side.
%   The offsets from the R-peak are rounded down to whole samples. The peak of a
%   wave is the segment extremum: the largest absolute value for P and T (either
%   polarity), the minimum for Q and S (negative deflections).
%
% Syntax:
%   [P, Q, R, S, T] = ecg_waves_soi_rr(ecg, rpeaks, r_referenced)
%
% Inputs:
%   ecg: Single-channel ECG, vector (any orientation; any unit).
%   rpeaks: R-peak sample indexes (1-based), or a binary vector of the ECG
%       length with ones at the R-peaks.
%   r_referenced: If true, the outputs are sample offsets relative to the
%       R-peak of each beat; if false, sample indexes (1-based) of the ECG.
%
% Outputs:
%   P, Q, R, S, T: N x 3 matrices (N R-peaks, samples): the onset (column 1),
%       peak (column 2) and offset (column 3) of the P, Q, R, S and T waves of
%       each beat. Points outside the record, or of beats too close to its
%       ends, are NaN.
%
% Notes:
%   An index vector that happens to have the length of the ECG is read as a
%   binary vector. With a single R-peak there is no RR interval, and every
%   point except the R-peak itself is NaN.
%
% Example:
%   % Segments of interest of an ECG sampled at fs with known R-peaks, relative to R:
%   [P, Q, R, S, T] = ecg_waves_soi_rr(ecg, rpeaks, true);
%   qt_window = [Q(:, 1), T(:, 3)] / fs;   % rough QT search window per beat (s from R)
%
% References:
%   Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based
%   electrocardiogram parameter estimation. IEEE Transactions on Signal
%   Processing 2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from ecgWavesSoI_RR (snake_case; ecgWavesSoI_RR remains as a
%       deprecated wrapper); Python port
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update and Python port
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if length(rpeaks) == length(ecg)
    rpeaks = find(rpeaks);
end
ecg = ecg(:);
rpeaks = rpeaks(:);
len = length(ecg);
% RR(i) precedes beat i and RR(i + 1) follows it; the first and last beats use the median RR on their open side.
RR = diff(rpeaks);
RR = [median(RR); RR; median(RR)];
P = nan(length(rpeaks), 3);
Q = nan(length(rpeaks), 3);
R = nan(length(rpeaks), 3);
S = nan(length(rpeaks), 3);
T = nan(length(rpeaks), 3);

for i = 1 : length(rpeaks)
    % P wave: 0.4 to 0.1 of the preceding RR before R; peak of either polarity (largest |ecg|).
    P(i, 1) = rpeaks(i) - floor(0.4 * RR(i));
    P(i, 3) = rpeaks(i) - floor(0.1 * RR(i));
    if P(i, 1) > 0 % the segment must start inside the record
        [~, I] = max(abs(ecg(P(i, 1) : P(i, 3))));
        P(i, 2) = I + P(i, 1) - 1;
    end
    % Q wave: the short segment just before R; its peak is the most negative sample.
    Q(i, 1) = rpeaks(i) - floor(0.1 * RR(i));
    Q(i, 3) = rpeaks(i) - floor(0.025 * RR(i));
    if Q(i, 1) > 0
        [~, I] = min(ecg(Q(i, 1) : Q(i, 3)));
        Q(i, 2) = I + Q(i, 1) - 1;
    end
    % S wave: just after R, scaled by the following RR; its peak is the most negative sample.
    S(i, 1) = rpeaks(i) + floor(0.04 * RR(i + 1));
    S(i, 3) = rpeaks(i) + floor(0.15 * RR(i + 1));
    if S(i, 3) <= len % the segment must end inside the record
        [~, I] = min(ecg(S(i, 1) : S(i, 3)));
        S(i, 2) = I + S(i, 1) - 1;
    end
    % R wave: from the Q offset to the S onset around the given R-peak.
    R(i, :) = [Q(i, 3), rpeaks(i), S(i, 1)];
    % T wave: 0.15 to 0.6 of the following RR after R; peak of either polarity.
    T(i, 1) = rpeaks(i) + floor(0.15 * RR(i + 1));
    T(i, 3) = rpeaks(i) + floor(0.6 * RR(i + 1));
    if T(i, 3) <= len
        [~, I] = max(abs(ecg(T(i, 1) : T(i, 3))));
        T(i, 2) = I + T(i, 1) - 1;
    end
end

% Points outside the record are not defined.
P(P < 1 | P > len) = nan;
Q(Q < 1 | Q > len) = nan;
R(R < 1 | R > len) = nan;
S(S < 1 | S > len) = nan;
T(T < 1 | T > len) = nan;

% Offsets from each beat's R-peak (the N x 1 R-peaks expand over the 3 columns).
if r_referenced
    P = P - rpeaks;
    Q = Q - rpeaks;
    R = R - rpeaks;
    S = S - rpeaks;
    T = T - rpeaks;
end
end
