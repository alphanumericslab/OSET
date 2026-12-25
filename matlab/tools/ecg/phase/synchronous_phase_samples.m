function [T0, T1] = synchronous_phase_samples(peaks, varargin)
% synchronous_phase_samples - Calculation of synchronous time instants from beat to
%   beat given a set of R-peaks, required for the periodic component analysis
%   (PiCA) algorithm.
%
%   Pairs each sample t0 with the sample t1 at the same point of the cardiac
%   cycle in the next beat. Periodic component analysis uses these pairs to
%   form the beat-lagged covariance x(:,T0) * x(:,T1)', whose generalized
%   eigenvectors with the covariance of x give the components most
%   periodic with the ECG (Sameni et al., 2008). Two modes:
%
%   - R-peaks only (default): within beat k (R_k <= t < R_k+1, RR_k =
%     R_k+1 - R_k), the beat is linearly time-scaled onto the next one:
%     T1 = R_k+1 + round((t - R_k) * RR_k+1 / RR_k). T0 runs from the first
%     to the second-to-last R-peak, and each R-peak maps to the next.
%   - Phase matching (when phase is given): the pairs of
%     find_in_phase_samples: T1(t) is the sample of the closest phase to
%     phase(t) in the window t + min(RR) ... t + max(RR) (RR in samples),
%     phases compared circularly (the difference wrapped to (-pi, pi], so
%     that phases close to +pi and -pi match). The window always contains
%     the sample of equal phase of the next beat and never t itself or the
%     previous beats (see find_in_phase_samples for the choice).
%
% Syntax:
%   [T0, T1] = synchronous_phase_samples(peaks)
%   [T0, T1] = synchronous_phase_samples(peaks, phase)
%
% Inputs:
%   peaks: R-peak impulse train (vector of length L, nonzero at the
%       R-peaks).
%   phase (optional): The ECG phase (rad, length L) obtained from
%       phase_calculator. Empty or omitted selects the R-peaks-only mode.
%
% Outputs:
%   T0: First (or reference) time instant vector (1-based sample indexes,
%       row vector).
%   T1: Second time vector having synchronous phases with T0 (1-based, same
%       size as T0).
%
% Notes:
%   - R-peaks-only mode: fewer than three R-peaks give empty outputs.
%   - Phase mode: T0 = 1 : NN with NN = L - prd - w (prd: rounded mean RR
%     interval, w = max(RR) - min(RR), in samples); T1 - T0 is between
%     min(RR) and max(RR). NN <= 0 gives empty outputs.
%
% Example:
%   % Beat-lagged covariance of a multichannel ECG x (channels x samples) for PiCA
%   [T0, T1] = synchronous_phase_samples(peaks);
%   C1 = x(:, T0) * x(:, T1)' / length(T0);
%
% References:
%   - R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel electrocardiogram
%     decomposition using periodic component analysis. IEEE Transactions on Biomedical Engineering,
%     55(8):1935-1940, Aug. 2008, doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2009: First release
%   2023: Combined deprecated versions SynchPhaseTimes and SynchPhaseTimes2
%   2026: Phase mode: T1 is counted from the actual start of the search window
%       and limited to the signal length (it was limited to the length of T1,
%       so the last beat mapped to one sample), and the phase difference is
%       circular (phases near +pi and -pi were treated as 2*pi apart). The
%       R-peaks-only mode is unchanged.
%   2026: Phase mode delegates to find_in_phase_samples (search window t +
%       min(RR) ... t + max(RR), was t + prd - w ... t + prd + w, which
%       contained t itself or the previous beats when w >= prd, e.g. one
%       missed or false R-peak, so that T1 could equal t)
%   2026: Phase mode: lags restricted to the next phase cycle by
%       find_in_phase_samples: when max(RR) >= 2*min(RR) (e.g. a missed
%       R-peak) the window also held the beat after next, whose sample was
%       paired whenever its phase was closer.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

I_peaks = find(peaks);
D = diff(I_peaks);
if nargin > 1 && ~isempty(varargin{1}) % Use pre-calculated ECG phase: phase-matching mode (formerly SynchPhaseTimes)
    % Shared phase-matched lag search of the PiCA functions
    [T0, T1] = find_in_phase_samples(peaks, varargin{1});
else % identical to deprecated function SynchPhaseTimes2
    if length(I_peaks) < 3
        T0 = [];
        T1 = [];
    else
        start = I_peaks(1);
        stop = I_peaks(end-1);

        % Map each sample of beat k linearly onto beat k + 1 (RR-ratio time scaling)
        T1 = zeros(1, stop - start + 1);
        k = 1;
        for t = start : stop
            T1(t - start + 1) = I_peaks(k + 1) + round((t - I_peaks(k)) * D(k + 1) / D(k));
            % Move to the next beat at its R-peak (both beats give the same T1 there)
            if t >= I_peaks(k + 1)
                k = k + 1;
            end
        end
        T0 = start : stop;
    end
end
