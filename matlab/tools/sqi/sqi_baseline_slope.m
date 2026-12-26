function [slope, starts, baseline] = sqi_baseline_slope(x, fs, opts)
% sqi_baseline_slope - Signal quality index: slope of the baseline wander in consecutive windows of each channel.
%
%   The baseline of each channel is estimated by two cascaded sliding
%   medians (de Chazal et al. 2004): a 200 ms median removes the P waves and
%   the QRS complexes, and a 600 ms median of its output removes the T waves,
%   leaving the slow wander of the isoelectric level. The record is then cut
%   into consecutive windows of window_s, and in each window the slope of the
%   baseline is the least-squares straight-line slope against time (unit per
%   second, signed). A large slope flags respiration or electrode-motion
%   wander. The Philips DXL algorithm calls baseline wander present when 'a
%   steady baseline wander exceeding 10mm/sec is present', i.e. 1 mV/s at the
%   standard gain of 10 mm/mV (1000 uV/s for a signal in uV).
%
%   The input must not be high-pass filtered: a high-pass filter removes the
%   wander that the index measures.
%
% Syntax:
%   [slope, starts, baseline] = sqi_baseline_slope(x, fs)
%   [slope, starts, baseline] = sqi_baseline_slope(..., Name=Value)
%
% Inputs:
%   x: Channels x samples (unit u, e.g. uV), as recorded, not high-pass
%      filtered; a vector (any orientation) is one channel.
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   window_s: Window length (s), at least 2 samples; consecutive, not
%      overlapping. A last window shorter than half a window is not a window
%      of its own: its samples join the previous window. Default: 1
%   median_ms: Lengths of the cascaded sliding medians (ms), applied in
%      order; each is rounded (half to even) to samples and made odd, and the
%      record ends are padded with the edge value. Default: [200, 600]
%
% Outputs:
%   slope: Channels x windows, the baseline slope (u per second; signed).
%      A one-sample record has slope 0.
%   starts: 1 x windows, the 1-based first sample of each window.
%   baseline: Channels x samples, the estimated baseline (unit u).
%
% References:
%   P. de Chazal, M. O'Dwyer, R. B. Reilly, Automatic classification of
%   heartbeats using ECG morphology and heartbeat interval features, IEEE
%   Transactions on Biomedical Engineering 2004;51(7):1196-1206,
%   doi:10.1109/TBME.2004.827359 (the 200 ms and 600 ms median filters).
%   Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J
%   (PH110C), 12/2025, Table 6-11 (Morphology Lead Measurements), parameter
%   WANDER, p. 105 of the PDF.
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port with
%       the same help text and comments.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.window_s (1,1) double = 1.0
    opts.median_ms double {mustBeVector} = [200.0, 600.0]
end
window_s = opts.window_s;
median_ms = opts.median_ms;

x = double(x);
if isvector(x), x = x(:).'; end
[n_ch, n] = size(x);
% Baseline: cascaded sliding medians along time, each channel on its own. The first (200 ms) removes the P waves
% and the QRS complexes, the second (600 ms) the T waves. Each length is rounded to an odd number of samples so
% that the median is centered on its sample; the ends are padded with the edge value.
b = x;
for m = median_ms(:).'
    w = max(1, np_round(m * fs / 1000.0));
    w = w + 1 - mod(w, 2);
    b = scipy_median_filter(b, w);
end
baseline = b;
% Consecutive windows of window_s (at least 2 samples, the fewest a slope needs). A short tail of less than half
% a window is not a window of its own: it joins the last window, which then runs to the end of the signal.
w = max(2, np_round(window_s * fs));
starts = 0 : w : n - 1; % 0-based here
if numel(starts) > 1 && n - starts(end) < w / 2
    starts = starts(1 : end-1);
end
nw = numel(starts);
slope = zeros(n_ch, nw);
for k = 1 : nw
    s0 = starts(k);
    if k == nw, e = n; else, e = s0 + w; end
    % Time in seconds, so that the slope is in u per second.
    t = (s0 : e - 1) / fs;
    % A one-sample window (a one-sample signal) has no slope; it keeps 0.
    if numel(t) < 2
        continue
    end
    % Least-squares slope of the baseline on time: sum((b - mean b) (t - mean t)) / sum((t - mean t)^2).
    tc = t - mean(t);
    seg = b(:, s0 + 1 : e);
    slope(:, k) = ((seg - mean(seg, 2)) * tc.') / sum(tc .^ 2);
end
starts = starts + 1;
end
