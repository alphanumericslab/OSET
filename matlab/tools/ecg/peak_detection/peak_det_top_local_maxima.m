function peaks = peak_det_top_local_maxima(x, half_win_len, number)
% peak_det_top_local_maxima - Impulse train of the largest local maxima of the absolute value of a signal.
%
%   A sample is a local maximum of |x| if it equals the maximum of |x| over
%   the window of +/- half_win_len samples centered on it (clipped at the
%   record edges). The local maxima are sorted by amplitude and the 'number'
%   largest ones are marked. Working on |x| makes the search independent of
%   the polarity, so that, for example, the 'number' strongest R-peaks (or
%   spikes) of a record can be picked with a window of about half a beat
%   period.
%
% Syntax:
%   peaks = peak_det_top_local_maxima(x, half_win_len, number)
%
% Inputs:
%   x: input signal, vector of length N (any orientation; any amplitude unit).
%   half_win_len: half length of the local maximum window, in samples
%       (rounded to an integer).
%   number: number of largest local maxima to keep.
%
% Outputs:
%   peaks: N x 1 impulse train with ones at the selected local maxima.
%
% Notes:
%   - All the local maxima that share the amplitude of a selected one are
%     marked, so more than 'number' samples can be marked (e.g. a flat,
%     saturated top).
%   - With 'number' larger than the number of local maxima, all of them are
%     marked.
%
% Example:
%   % The 10 largest beats of an ECG at 500 Hz (window +/- 0.3 s)
%   peaks = peak_det_top_local_maxima(ecg, 150, 10);
%   idx = find(peaks);
%
% Revision History:
%   2019: First release.
%   2026: Renamed from LocalPeakDetection (snake_case); LocalPeakDetection
%       remains as a deprecated wrapper. 'number' larger than the number of
%       local maxima returns all of them (it stopped the function with an
%       indexing error).
%
% Authors:
%   Reza Sameni, 2019-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

N = length(x);
local_max = zeros(N, 1);
peaks = zeros(N, 1);
half_win_len = round(half_win_len);

% Local maxima of |x| over +/- half_win_len samples (polarity-free)
x = abs(x);
for j = 1 : N
    index = max(j - half_win_len, 1) : min(j + half_win_len, N);
    if max(x(index)) == x(j)
        local_max(j) = 1;
    end
end

% Mark the 'number' largest local maxima
Y = sort(x(local_max == 1), 'descend');
for i = 1 : min(number, length(Y))
    ind = find(x == Y(i)); % local maxima with that amplitude
    peaks(ind(local_max(ind) == 1)) = 1;
end
end
