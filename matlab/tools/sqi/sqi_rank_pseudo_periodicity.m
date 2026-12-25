function [values, ranking] = sqi_rank_pseudo_periodicity(x, peaks)
% sqi_rank_pseudo_periodicity - Channel ranking by pseudo-periodicity: mean squared deviation of the beats from their robust weighted average.
%
%   For each channel, the beats are cut around the R-peaks of that channel
%   in windows of 2*winL samples, winL = round(RR/2) for the mean RR
%   interval, from winL - 1 samples before to winL samples after each peak
%   (zero-padded where the window leaves the record). The beats are averaged
%   by robust_weighted_average (each beat weighted by the inverse of its
%   residual variance about the average, so that noisy beats count less),
%   and the index is the mean squared difference between the beats and the
%   average beat. A channel whose beats repeat closely has a small index, so the
%   channels are ranked by increasing index. The index is in the squared
%   unit of x: channels of comparable scale (e.g. normalized components of a
%   source separation) should be compared.
%
% Syntax:
%   [values, ranking] = sqi_rank_pseudo_periodicity(x, peaks)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit, the same
%      for all channels), e.g. the independent components of an abdominal
%      (fetal) ECG recording.
%   peaks: Cell array with the R-peak impulse train of each channel (1 x
%      samples, ones at the R-peaks, zeros elsewhere; at least two peaks).
%
% Outputs:
%   values: Index values of the channels, sorted (best first): the mean squared
%      deviation of the beats from their robust average, in squared units of x.
%   ranking: Channel numbers in the same order (best first).
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI1 (snake_case); SQI1 remains as a deprecated
%       wrapper. Calls robust_weighted_average (formerly RWAverage).
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: help and comments
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[CH, ~] = size(x);
ind = zeros(1, CH);
for ch = 1 : CH
    Peakloc = find(peaks{ch});
    T = mean(diff(Peakloc));
    % Beats of one mean RR interval: winL - 1 samples before to winL samples after each peak
    winL = round(T/2);
    RWAmatrix = zeros(0, 2*winL);
    i = 1;
    % Peaks closer than winL samples to the start: zero-pad the missing samples on the left
    while Peakloc(i) < winL
        RWAmatrix(i, 1 : 2*winL) = [zeros(1, winL - Peakloc(i)) x(ch, 1 : Peakloc(i) + winL)];
        i = i + 1;
    end
    % Other peaks: the full window, or zero-padded on the right where it leaves the record
    for j = i : length(Peakloc) - 1
        if Peakloc(j) + winL <= length(x(ch, :))
            RWAmatrix(j, 1 : 2*winL) = x(ch, Peakloc(j) - winL + 1 : Peakloc(j) + winL);
        else
            tail = x(ch, Peakloc(j) - winL + 1 : end);
            RWAmatrix(j, 1 : 2*winL) = [tail zeros(1, 2*winL - length(tail))];
        end
    end
    % Last peak, zero-padded on the right when the record ends within its window
    tail = x(ch, Peakloc(end) - winL + 1 : end);
    if 2*winL > length(tail)
        RWAmatrix(length(Peakloc), 1 : 2*winL) = [tail zeros(1, 2*winL - length(tail))];
    else
        RWAmatrix(length(Peakloc), 1 : 2*winL) = x(ch, Peakloc(end) - winL + 1 : Peakloc(end) + winL);
    end
    % Robust average beat, and the mean squared deviation of the beats from it
    mk = robust_weighted_average(RWAmatrix);
    ind(ch) = mean(mean((RWAmatrix - ones(size(RWAmatrix, 1), 1) * mk).^2));
end

% Ranking (ascending: the smallest deviation is the best)
[values, ranking] = sort(ind);
end
