function [peaks, r] = peak_det_matched_filter_robust(ref, fs, h, fmax, varargin)
% peak_det_matched_filter_robust - R-peak detection by template matched filtering and an iterated sliding-window maximum search.
%
%   The ECG is filtered by the time-reversed template h, i.e. correlated
%   with h (the matched filter of h in white noise), and the output r is
%   advanced by w - 1 samples, w = round(L/2) with L = length(h), so that
%   r(n) matches the template placed with its middle sample at n (sample w
%   of h for odd L, sample w + 1 for even L), as in peak_det_matched_filter:
%   for odd L the R-peak at the template centre is detected at its true
%   position. Unlike
%   peak_det_matched_filter, no amplitude threshold is used: the R-peaks are
%   the positive peaks of r found by peak_det_local_search, i.e. the samples
%   that are the maximum of r within +/- floor(0.5*fs/fmax) samples. With
%   itr > 1 the search is repeated with the rate set to 1.05 / (median RR
%   interval of the previous pass), so that the window adapts to the actual
%   heart rate. The absence of a global threshold makes
%   the detector insensitive to a few large artefacts, at the cost of one
%   detection per window also in beat-free segments.
%
% Syntax:
%   [peaks, r] = peak_det_matched_filter_robust(ref, fs, h, fmax)
%   [peaks, r] = peak_det_matched_filter_robust(ref, fs, h, fmax, itr)
%
% Inputs:
%   ref: ECG signal, vector of N samples (row or column), baseline wander
%       removed (any amplitude unit).
%   fs: sampling frequency in Hz.
%   h: template waveform, vector of L samples (e.g. a typical QRS complex,
%       with its R-peak near the middle; any unit, usually that of ref).
%   fmax: maximum expected heart rate in Hz; it sets the first-pass half
%       window floor(0.5*fs/fmax) samples.
%   itr (optional): number of passes of the peak search (1 to 3, as
%       supported by peak_det_local_search). Default: 1.
%
% Outputs:
%   peaks: binary impulse train of the detected R-peaks (ones at the
%       R-peaks), 1 x N row vector.
%   r: matched filter output, 1 x N (units of ref times units of h).
%
% Notes:
%   - A flat top of r (equal neighbouring values) gives several adjacent
%     peaks.
%
% Example:
%   % R-peaks of an ECG sampled at 500 Hz with a QRS template, heart rate
%   % below 3 Hz, two passes
%   [peaks, r] = peak_det_matched_filter_robust(ecg, 500, qrs_template, 3, 2);
%   idx = find(peaks);
%
% References:
%   Turin, G. L. (1960). An introduction to matched filters. IRE
%   Transactions on Information Theory, 6(3), 311-329, doi:10.1109/TIT.1960.1057571.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version PeakDetection4()
%   2026: Odd template length: w = round(L/2) (it was floor(L/2)), as in
%       peak_det_matched_filter; r and the detected peaks were one sample
%       late. A column vector ref is accepted.
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(varargin)
    itr = 1; % default: one pass
else
    itr = varargin{1};
end

ref = ref(:).'; % row vector, so a column ref is accepted
N = length(ref);
L = length(h);

h = h(end:-1:1); % Reverse the template waveform

w = round(L/2); % alignment sample of the template (its middle; as peak_det_matched_filter)

% Matched filtering: correlation with the template, advanced by w - 1 samples
% (zeros appended so that the end of ref is filtered too)
r = filter(h, 1, [ref zeros(1, w-1)]);
r = r(w : N+w-1);

% Positive peaks of r: maxima over windows of half the shortest beat period,
% optionally refined from the median RR interval (itr passes)
peaks = peak_det_local_search(r, fmax/fs, 1, itr);
