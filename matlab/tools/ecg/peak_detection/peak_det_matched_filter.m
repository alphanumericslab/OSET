function [peaks, mn, r] = peak_det_matched_filter(x, fs, h, th, fmax)
% peak_det_matched_filter - R-peak detection by template matched filtering and local-maximum search.
%
%   The signal is filtered by the time-reversed template h, i.e. correlated
%   with h, which is the matched filter of h in white noise: its output r
%   peaks where a segment of x resembles the template, with the largest
%   signal-to-noise ratio for a known waveform in white noise. The output is
%   advanced by w - 1 samples, w = round(L/2) with L = length(h), so that
%   r(n) matches the template placed with its middle sample at n (sample w
%   of h for odd L, sample w + 1 for even L). Values of r below
%   th times its maximum are set to zero, and every remaining sample that is
%   the maximum of r within +/- round(fs/fmax) samples is marked as an R-peak.
%   On request, the detected beats are also averaged into a template-length
%   average beat mn (see Outputs), which can serve as a refined template for
%   a second pass.
%
% Syntax:
%   [peaks, mn, r] = peak_det_matched_filter(x, fs, h, th, fmax)
%
% Inputs:
%   x:      ECG signal, vector of N samples (row or column), baseline
%           wander removed (any amplitude unit: the threshold is relative).
%   fs:     sampling frequency in Hz.
%   h:      template waveform, vector of L samples (e.g. a typical QRS
%           complex or average beat, with its R-peak near the middle; any
%           unit, usually that of x).
%   th:     detection threshold, a fraction of the maximum of the matched
%           filter output (e.g. 0.3).
%   fmax:   maximum expected heart rate in Hz; two peaks are at least about
%           fs/fmax samples apart.
%
% Outputs:
%   peaks:  binary impulse train of the detected R-peaks, 1 x N row vector.
%   mn:     Average beat (1 x L, L = length(h); units of h): the inverse-residual-variance
%           weighted average of the segments of the detected beats (the L
%           samples starting L - w samples before each detected peak, i.e.
%           aligned with the template as in r), scaled to the energy of the
%           template h. Each beat's weight is
%           1/var(beat - plain mean of the beats), normalized to sum to 1, so
%           noisy beats count less.
%           Beats whose segment is cut by the record edges are left out when
%           at least one complete beat exists; otherwise they are used, padded
%           with zeros where they were cut. One beat: that beat. Beats with a
%           zero residual variance (e.g. identical beats): their plain mean.
%           No beat detected: NaN(1, L), with the warning
%           peak_det_matched_filter:noBeats.
%   r:      matched filter output after thresholding, 1 x N (zero below
%           th*max(r); units of x times units of h).
%
% Notes:
%   - The threshold is relative to the largest matched filter output over
%     the whole record, so a single large artefact can mask smaller beats.
%   - A flat top of r (equal neighbouring values) gives several adjacent
%     peaks.
%   - mn is computed only when it is requested (nargout > 1).
%
% Example:
%   % R-peaks of an ECG sampled at 500 Hz with a QRS template, heart rate
%   % below 3 Hz (180 bpm); mn is the refined average beat
%   [peaks, mn] = peak_det_matched_filter(ecg, 500, qrs_template, 0.3, 3);
%   idx = find(peaks);
%
% References:
%   Turin, G. L. (1960). An introduction to matched filters. IRE
%   Transactions on Information Theory, 6(3), 311-329, doi:10.1109/TIT.1960.1057571.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version PeakDetection3()
%   2026: The stored beat segments have the template length L (they had
%       L+1 samples for odd L, and the mn output failed); mn averages the
%       detected beats only (the zero rows of the above-threshold samples
%       that are not peaks biased the mean and made the weights about
%       1/(beat power)); edge-cut beats left out when a complete beat
%       exists; guards for zero, one and identical beats
%   2026: Even template length: the beat segments of mn started one sample
%       after the template alignment (mn was one sample late); now aligned.
%   2026: A column vector x is accepted (it failed at the zero padding).
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = x(:).'; % row vector, so a column x is accepted
N = length(x);
L = length(h);

h = h(end:-1:1); % Reverse the template waveform

w = round(L/2);

% Matched filtering: correlation with the template, advanced by w - 1 samples
% (zeros appended so that the end of x is filtered too)
r = filter(h, 1, [x zeros(1, w-1)]);
r = r(w : N+w-1);
r(r < th*max(r)) = 0; % Thresholding: set values below th*max(r) to 0

peaks = zeros(1, length(x));

% R-peaks: above-threshold samples that are the maximum of r within
% +/- round(fs/fmax) samples
if nargout == 1 % only peaks output requested
    wlen2 = round(fs/fmax);
    I = find(r > 0);

    for i = 1 : length(I)
        ind = max(1, I(i)-wlen2) : min(N, I(i)+wlen2);
        if max(r(ind)) == r(I(i))
            peaks(I(i)) = 1;
        end
    end
else % peaks and mn outputs requested
    wlen2 = round(fs/fmax);
    I = find(r > 0);

    for i = 1 : length(I)
        ind = max(1, I(i)-wlen2) : min(N, I(i)+wlen2);
        if max(r(ind)) == r(I(i))
            peaks(I(i)) = 1;
        end
    end

    % Segments of the detected beats only: L samples starting L - w samples
    % before each peak (the template alignment of r, for odd and even L)
    J = find(peaks);
    if isempty(J)
        warning('peak_det_matched_filter:noBeats', 'No beat detected: mn is NaN.');
        mn = nan(1, L);
        return
    end
    first = J + w - L; % first sample of each segment
    complete = first >= 1 & first + L - 1 <= N;
    if any(complete) % leave out the beats cut by the record edges
        first = first(complete);
    end
    seg = zeros(length(first), L);
    for i = 1 : length(first)
        k = first(i) : first(i) + L - 1;
        in = k >= 1 & k <= N; % zeros where an edge beat is cut (aligned)
        seg(i, in) = x(k(in));
    end

    if size(seg, 1) == 1
        mn = seg;
    else
        % Robust weighted averaging: weights are inverse residual variances
        mn0 = mean(seg, 1);
        noise = seg - mn0(ones(size(seg, 1), 1), :);
        vr = var(noise, [], 2);
        if any(vr == 0) % beats equal to the mean: their plain mean
            mn = mean(seg(vr == 0, :), 1);
        else
            sm = sum(1 ./ vr);
            weight = 1 ./ (vr * sm);
            mn = weight' * seg;
        end
    end

    mn = sqrt(sum(h.^2)) * mn / sqrt(sum(mn.^2));
end
