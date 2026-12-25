function [P, Q, R, S, T] = ecg_waves_soi_rrt(ecg, rpeaks, fs, r_referenced)
% ecg_waves_soi_rrt - Approximate onsets, peaks and offsets of the P, Q, R, S and T waves of every
%   beat from the RR intervals and fixed durations (segments of interest for the Gaussian wave fits).
%
%   'RR-interval and time based' version of ecg_waves_soi_rr: the Q segment
%   and the T-segment onset are fixed durations; the other limits are
%   fractions of the RR interval (the one before the beat for the P wave,
%   the one after it for the S and T waves; the median RR interval at the
%   record ends). The peak is the segment extremum (P: largest absolute
%   value; Q, S: minimum; T: maximum). The segments are coarse windows that
%   initialise and bound the Gaussian fits of the waves (e.g.
%   qt_params_gaus_fit_cl), not a delineation.
%       P: [R - 0.4 RR, R - 0.1 RR]       Q: [R - 80 ms, R - 20 ms]
%       S: [R + 0.04 RR, R + 0.15 RR]     T: [R + 100 ms, R + 0.6 RR]
%       R: [Q offset, R-peak, S onset]
%
% Syntax:
%   [P, Q, R, S, T] = ecg_waves_soi_rrt(ecg, rpeaks, fs, r_referenced)
%
% Inputs:
%   ecg: Single-channel ECG (vector, any orientation; any unit).
%   rpeaks: R-peak sample indexes (1-based), or a binary vector of the ECG length with
%       ones at the R-peaks.
%   fs: Sampling frequency (Hz).
%   r_referenced: If true, the outputs are sample offsets relative to the
%       R-peak of each beat; if false, sample indexes (1-based) of the ECG.
%
% Outputs:
%   P, Q, R, S, T: N x 3 matrices (N R-peaks, samples): the onset (column 1),
%       peak (column 2) and offset (column 3) of the P, Q, R, S and T waves of
%       each beat. Points outside the record, or of beats too close to its
%       ends, are NaN.
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions
%   on Signal Processing 70 (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from ecgWavesSoI_RRT (snake_case); ecgWavesSoI_RRT remains as a
%       deprecated wrapper. Segments outside the record give NaN (they
%       stopped the function with an indexing error).
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A binary R-peak marker of the ECG length becomes the R-peak indexes.
if length(rpeaks) == length(ecg)
    rpeaks = find(rpeaks);
end
ecg = ecg(:);
rpeaks = rpeaks(:);
len = length(ecg);
RR = diff(rpeaks);
% RR(i) and RR(i + 1) are the intervals before and after beat i; the median RR interval stands in for
% the missing ones at the record ends.
RR = [median(RR); RR; median(RR)];
P = nan(length(rpeaks), 3);
Q = nan(length(rpeaks), 3);
R = nan(length(rpeaks), 3);
S = nan(length(rpeaks), 3);
T = nan(length(rpeaks), 3);

for i = 1 : length(rpeaks)
    % Each extremum is searched only when its segment lies inside the record; otherwise the peak stays NaN.
    % P wave: [R - 0.4 RR, R - 0.1 RR] of the preceding RR interval, peak of either polarity
    P(i, 1) = rpeaks(i) - floor(0.4 * RR(i));
    P(i, 3) = rpeaks(i) - floor(0.1 * RR(i));
    if P(i, 1) > 0
        [~, I] = max(abs(ecg(P(i, 1) : P(i, 3))));
        P(i, 2) = I + P(i, 1) - 1;
    end
    % Q wave: fixed 80 to 20 ms before the R-peak, the minimum
    Q(i, 1) = rpeaks(i) - floor(0.08 * fs);
    Q(i, 3) = rpeaks(i) - floor(0.02 * fs);
    if Q(i, 1) > 0
        [~, I] = min(ecg(Q(i, 1) : Q(i, 3)));
        Q(i, 2) = I + Q(i, 1) - 1;
    end
    % S wave: [R + 0.04 RR, R + 0.15 RR] of the following RR interval, the minimum
    S(i, 1) = rpeaks(i) + floor(0.04 * RR(i + 1));
    S(i, 3) = rpeaks(i) + floor(0.15 * RR(i + 1));
    if S(i, 3) <= len
        [~, I] = min(ecg(S(i, 1) : S(i, 3)));
        S(i, 2) = I + S(i, 1) - 1;
    end
    % R wave: from the Q offset to the S onset
    R(i, :) = [Q(i, 3), rpeaks(i), S(i, 1)];
    % T wave: from 100 ms after the R-peak to 0.6 RR, the maximum (an upright T wave is assumed)
    T(i, 1) = rpeaks(i) + floor(0.1 * fs);
    T(i, 3) = rpeaks(i) + floor(0.6 * RR(i + 1));
    if T(i, 3) <= len
        [~, I] = max(ecg(T(i, 1) : T(i, 3)));
        T(i, 2) = I + T(i, 1) - 1;
    end
end

% Onsets and offsets outside the record are NaN.
P(P < 1 | P > len) = nan;
Q(Q < 1 | Q > len) = nan;
R(R < 1 | R > len) = nan;
S(S < 1 | S > len) = nan;
T(T < 1 | T > len) = nan;

% Offsets relative to each beat's R-peak (the NaN points stay NaN).
if r_referenced
    P = P - rpeaks;
    Q = Q - rpeaks;
    R = R - rpeaks;
    S = S - rpeaks;
    T = T - rpeaks;
end
end
