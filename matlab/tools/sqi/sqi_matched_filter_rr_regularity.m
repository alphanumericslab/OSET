function [ind, peaks, ch] = sqi_matched_filter_rr_regularity(x, f, fs, varargin)
% sqi_matched_filter_rr_regularity - Signal quality index: regularity of the RR intervals of the
%   peaks of fixed-template matched filters.
%
%   Each channel is correlated with three fixed QRS-like templates over
%   +/-20 ms (a Gaussian of 7 ms width parameter, its derivative, and a
%   Mexican-hat-like shape: a 5-ms Gaussian with two negative side lobes at
%   +/-7 ms), each normalized to unit energy, and with their negatives, so
%   that QRS complexes of either polarity and of monophasic or biphasic shape
%   are matched. Peaks are detected in each of the six outputs
%   (peak_det_local_search with the expected rate f) and the standard
%   deviation of their RR intervals is computed, the first and last two
%   intervals excluded (edge effects of the filters and of the peak search).
%   The index of a channel is the smallest of its six values: a channel with
%   a clean, regular ECG gives a nearly constant RR interval for at least one
%   template. Smaller values indicate better channels; the index assumes a
%   regular rhythm over the segment. A filter output with fewer than two RR
%   intervals left (fewer than seven peaks) gives NaN, which is ignored by the
%   minimum; a channel whose six values are all NaN has the index NaN.
%
% Syntax:
%   [ind, peaks, ch] = sqi_matched_filter_rr_regularity(x, f, fs)
%   [ind, peaks, ch] = sqi_matched_filter_rr_regularity(x, f, fs, num_peak_det_itr)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   f: Expected heart rate (Hz).
%   fs: Sampling frequency (Hz).
%   num_peak_det_itr (optional): Number of iterations of
%       peak_det_local_search. Default: 1.
%
% Outputs:
%   ind: Index of each channel (channels x 1): the RR-interval standard
%       deviation (samples).
%   peaks: Peak impulse train of the best template of the best channel
%       (1 x samples).
%   ch: Best channel, the one with the smallest index (1-based).
%
% Revision History:
%   2010: First release
%   2026: Renamed from ChannelIndex10 (snake_case); ChannelIndex10 remains as
%       a deprecated wrapper. peaks is a row vector (it was 1 x 1 x samples).
%       A filter output with fewer than two RR intervals left after excluding
%       the first and last two scores NaN (with exactly one, the STD was 0,
%       the best possible score).
%   2026: The matched-filter outputs are shifted back by the full filter
%       delay, so the peaks fall on the QRS centers (they were one sample
%       late).
%
% Authors:
%   Reza Sameni, 2010
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1})
    num_peak_det_itr = varargin{1};
else
    num_peak_det_itr = 1;
end

% QRS-like templates over +/-20 ms: a Gaussian, its derivative and a Mexican-hat-like shape
t1 = -.02 : 1/fs : .02;
template1 = exp(-t1.^2/(0.007)^2);
t2 = -.02 : 1/fs : .02 + 1/fs;
template2 = diff(exp(-t2.^2/(0.007)^2));
t3 = -.02 : 1/fs : .02;
template3 = -.2*exp(-(t3 + .007).^2/(0.005)^2) + exp(-t3.^2/(0.005)^2) - .2*exp(-(t3 - .007).^2/(0.005)^2);
templates = {template1, template2, template3};

L = size(x, 1);
N = size(x, 2);
score = zeros(6, L);
ppeaks = zeros(6, L, N);
for i = 1 : L
    xx = x(i, :);
    % Matched filtering: the time-reversed template normalized to unit energy, the output shifted back
    % by half the template length (the filter delay of a template of 2w+1 samples centered on its middle
    % sample), so that a peak falls on the QRS center; rows 2m-1 and 2m hold a template and its negative
    r = zeros(6, N);
    for m = 1 : 3
        h = templates{m}(end : -1 : 1);
        w = floor(length(h)/2);
        rm = filter(h, sqrt(sum(h.^2)), [xx zeros(1, w)]);
        r(2*m - 1, :) = rm(w + 1 : N + w);
        r(2*m, :) = -r(2*m - 1, :);
    end
    % RR-interval regularity of the peaks of each of the six outputs
    for kk = 1 : 6
        ppeaks(kk, i, :) = peak_det_local_search(r(kk, :), f/fs, 1, num_peak_det_itr);
        I = find(ppeaks(kk, i, :));
        d = diff(I);
        d_inner = d(3 : end - 2); % first and last two RR intervals excluded
        if length(d_inner) < 2
            score(kk, i) = NaN; % the STD of fewer than two values is undefined (it was 0, the best score)
        else
            score(kk, i) = std(d_inner);
        end
    end
end

% Best template of each channel, then the best channel (min ignores NaN)
[ind, I] = min(score, [], 1);
ind = ind';
[~, ch] = min(ind);
peaks = squeeze(ppeaks(I(ch), ch, :))';
end
