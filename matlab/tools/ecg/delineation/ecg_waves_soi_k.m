function [P, Q, R, S, T] = ecg_waves_soi_k(ecg, rpeaks, r_referenced)
% ecg_waves_soi_k - Approximate P, Q, R, S and T wave onsets, peaks and offsets of every beat from ECG knots.
%
%   Gives rough wave boundaries of each beat, used as the segments of interest
%   (initial values and search windows) of the Gaussian wave fits of the QT
%   analysis (Fattahi and Sameni 2022). This is the 'knot based' variant of the
%   ecg_waves_soi_* family: in each search segment, three knots are found with
%   findknots (value distance), namely the two end points and the sample
%   farthest (in amplitude) from the line joining them. The middle knot is
%   taken as the wave peak, since a wave is the largest excursion from the
%   straight line across its segment. Per beat, with R the R-peak:
%       Q: peak = middle knot of [R - 0.4 RR, R]; onset = peak - 0.05 RR;
%          offset = sample between the peak and the R-peak closest to the
%          onset (isoelectric) level
%       P: the three knots of [R - 0.4 RR, Q onset]
%       S: peak = middle knot of [R, R + 0.15 RR]; offset = peak + 0.05 RR;
%          onset = sample between the R-peak and the peak closest to the
%          offset (ST) level
%       T: peak = middle knot of [R + 0.1 RR, R + 0.6 RR]; onset = peak -
%          0.2 RR; offset = peak + 0.25 RR
%       R: [Q offset, R-peak, S onset]
%   RR is the RR interval before the beat for the P and Q waves, and after
%   the beat for the S and T waves (the median RR interval for the first and
%   last beats). The fractions of RR are fixed heuristics of the method.
%
% Syntax:
%   [P, Q, R, S, T] = ecg_waves_soi_k(ecg, rpeaks, r_referenced)
%
% Inputs:
%   ecg: Single-channel ECG (vector, any orientation; any unit).
%   rpeaks: R-peak sample indexes (1-based), or a binary vector of the ECG
%       length with ones at the R-peaks.
%   r_referenced: If true, the outputs are sample offsets relative to the
%       R-peak of each beat; if false, sample indexes (1-based) of the ECG.
%
% Outputs:
%   P, Q, R, S, T: N x 3 matrices (N R-peaks, samples): the onset (column 1),
%       peak (column 2) and offset (column 3) of the P, Q, R, S and T waves of
%       each beat. Points outside the record, of beats too close to its
%       ends, or of segments with fewer than three samples, are NaN. With a
%       single R-peak there is no RR interval, and every point except the
%       R-peak itself is NaN.
%
% Example:
%   % Segments of interest of a lead II ECG (sampling frequency fs) with
%   % R-peaks from a QRS detector, and a rough QT interval of each beat:
%   [P, Q, R, S, T] = ecg_waves_soi_k(ecg, rpeaks, false);
%   qt = (T(:, 3) - Q(:, 1)) / fs; % s
%
% References:
%   Fattahi D, Sameni R. Cramér-Rao lower bounds of model-based
%   electrocardiogram parameter estimation. IEEE Transactions on Signal
%   Processing 2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from ecgWavesSoI_k (snake_case; ecgWavesSoI_k remains as a
%       deprecated wrapper). The knots are ECG sample indexes (they were one
%       sample late); segments outside the record or shorter than three
%       samples give NaN (they stopped the function with an indexing error).
%       The S offset and the T onset and offset use the RR interval after the
%       beat, as their search segments and the other ecg_waves_soi_*
%       functions do (they used the RR interval before the beat); results
%       change for irregular rhythms.
%   2026 (v5.1.0): with a single R-peak every point except the R-peak is NaN
%       (the missing RR interval made the search segments the whole record)
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A binary R-peak mask of the ECG length is turned into indexes.
if length(rpeaks) == length(ecg)
    rpeaks = find(rpeaks);
end
ecg = ecg(:);
rpeaks = rpeaks(:);
len = length(ecg);
RR = diff(rpeaks);
RR = [median(RR); RR; median(RR)]; % RR interval before and after each beat
P = nan(length(rpeaks), 3);
Q = nan(length(rpeaks), 3);
R = nan(length(rpeaks), 3);
S = nan(length(rpeaks), 3);
T = nan(length(rpeaks), 3);

for i = 1 : length(rpeaks)
    % Q wave: largest excursion in the 0.4 RR before the R-peak; the offset is
    % where the upstroke returns to the onset level.
    k = segment_knots(ecg, rpeaks(i) - floor(0.4 * RR(i)), rpeaks(i));
    if numel(k) == 3
        Q(i, 2) = k(2);
        Q(i, 1) = Q(i, 2) - ceil(0.050 * RR(i));
        if Q(i, 1) >= 1
            [~, I] = min(abs(ecg(Q(i, 2) : rpeaks(i)) - ecg(Q(i, 1)))); % closest to the isoelectric level
            Q(i, 3) = Q(i, 2) + I - 1;
        end
    end
    % P wave: searched between the start of the window and the Q onset.
    if ~isnan(Q(i, 1))
        k = segment_knots(ecg, rpeaks(i) - floor(0.4 * RR(i)), Q(i, 1));
        if numel(k) == 3
            P(i, :) = k;
        end
    end
    % S wave: largest excursion in the 0.15 RR after the R-peak; the onset is where
    % the R downstroke reaches the offset (ST) level.
    s = rpeaks(i);
    k = segment_knots(ecg, s, rpeaks(i) + ceil(0.15 * RR(i + 1)));
    if numel(k) == 3
        S(i, 2) = k(2);
        S(i, 3) = S(i, 2) + ceil(0.050 * RR(i + 1)); % RR after the beat, as the S segment
        if S(i, 3) <= len
            [~, I] = min(abs(ecg(s : S(i, 2)) - ecg(S(i, 3)))); % closest to the ST level
            S(i, 1) = s + I - 1;
        end
    end
    % R wave: bounded by the Q offset and the S onset.
    R(i, :) = [Q(i, 3), rpeaks(i), S(i, 1)];
    % T wave: largest excursion between 0.1 and 0.6 RR after the R-peak;
    % its boundaries are fixed fractions of RR around the peak.
    k = segment_knots(ecg, rpeaks(i) + floor(0.1 * RR(i + 1)), rpeaks(i) + floor(0.6 * RR(i + 1)));
    if numel(k) == 3
        T(i, 2) = k(2);
        T(i, 3) = T(i, 2) + floor(0.25 * RR(i + 1)); % RR after the beat, as the T segment
        T(i, 1) = T(i, 2) - floor(0.20 * RR(i + 1));
    end
end

% Points outside the record (beats near its ends) are not delineated.
P(P < 1 | P > len) = nan;
Q(Q < 1 | Q > len) = nan;
R(R < 1 | R > len) = nan;
S(S < 1 | S > len) = nan;
T(T < 1 | T > len) = nan;

% Optionally express every point relative to its own R-peak.
if r_referenced
    P = P - rpeaks;
    Q = Q - rpeaks;
    R = R - rpeaks;
    S = S - rpeaks;
    T = T - rpeaks;
end
end

function k = segment_knots(ecg, s, e)
% segment_knots - Three knots of ecg(s : e) by findknots (value distance),
% returned as ECG sample indexes (findknots gives 1-based indexes within the
% segment, hence the s - 1 shift). The segment is clipped to the record; [] when
% fewer than three samples remain, so that the caller leaves the wave as NaN.
% A NaN limit (no RR interval: a single R-peak) is no segment; max and min
% ignore NaN and would make it the record's end.
if isnan(s) || isnan(e)
    k = [];
    return
end
s = max(1, s);
e = min(length(ecg), e);
if e - s + 1 < 3
    k = [];
else
    k = findknots(ecg(s : e), 3, 'Value') + s - 1;
end
end
