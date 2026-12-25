function [spikes, amplitude, extent, residual] = pace_spike_detect(x, fs, opts)
% pace_spike_detect - Detection of artificial pacemaker stimuli (pace spikes) in a multichannel surface ECG.
%
%   A pacemaker stimulus lasts 0.1 to 2 ms (often 0.2-0.5 ms), much less than
%   any wave of cardiac origin (a QRS component lasts 10 ms or more). On the
%   body surface it is a narrow, steep deflection seen at the same instant in
%   most leads. The detector takes the residual of each channel after a short
%   sliding median filter (a median over median_ms, which removes a deflection
%   narrower than half the window and leaves the cardiac waves almost
%   unchanged: on a QRS slope the residual is at most about one sample step)
%   and marks the instants where the residual exceeds amp_th in at least
%   min_channels channels at once (each channel's residual magnitude is
%   taken as its largest over the sample and its two neighbours, since the
%   recorder's anti-alias filter smears a stimulus over one or two samples).
%   Instants at most merge_ms apart are one stimulus; its sample is the
%   candidate instant with the largest residual energy summed over the
%   channels.
%
%   Sampling limit: at 500 Hz (2 ms per sample, the rate of most resting ECG
%   machines and of PTB-XL) a stimulus shorter than one sample is seen only
%   through the recorder's anti-alias filter, smeared over one or two samples
%   and reduced in amplitude, or not at all; the detector finds only stimuli
%   that leave such a trace (Fairweather et al. 2007: 'artificial electronic
%   pacing stimuli can be as brief as 0.2 ms, so many are not detected and
%   displayed' at 500 samples/s; Jennings et al. 2009: 46 of 63 paced ECGs
%   correct at 500 samples/s, 62 of 63 at 32,000 samples/s). The two stimuli
%   of a biventricular pacemaker, 2-11 ms apart (Fairweather et al. 2007),
%   are resolved only when they are more than merge_ms apart. Signals
%   recorded by machines that remove or replace the spikes before storing the
%   samples cannot be analysed this way.
%
% Syntax:
%   [spikes, amplitude, extent, residual] = pace_spike_detect(x, fs)
%   [spikes, amplitude, extent, residual] = pace_spike_detect(..., Name=Value)
%
% Inputs:
%   x: Channels x samples, in microvolts, as recorded (no low-pass filtering
%      beyond the recorder's; a vector of any orientation is one channel). Pass linearly
%      independent leads (e.g. I, II, V1-V6): a derived lead repeats the spike
%      of the leads it is computed from.
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   amp_th: Smallest residual (uV) of a spike in one channel. Default: 250
%      (chosen on PTB-XL 500 Hz records; it equals the lower spike amplitude
%      printed in the GE 12SL Physician's Guide, p. 22)
%   min_channels: Smallest number of channels in which the spike
%      exceeds amp_th at the same instant (within one sample); all channels
%      when x has fewer. Default: 3
%   median_ms: Length of the sliding median (ms), rounded (half to
%      even) to samples, at least min_median_samples, then made odd.
%      Default: 10 (5 samples at 500 Hz)
%   merge_ms: Detections at most this far apart (ms, rounded to samples; at
%      least one sample) are one spike. Default: 4
%   min_median_samples: Smallest length of the sliding median
%      (samples), before it is made odd. Default: 3
%
% Outputs:
%   spikes: 1 x spikes, the 1-based sample index of each spike (empty when
%      none is found).
%   amplitude: Channels x spikes, the signed residual (uV) of each channel at
%      each spike (the largest-magnitude residual within one sample of it).
%   extent: 2 x spikes, the first and last 1-based sample of each spike (the
%      samples, merged as above, where the residual exceeds amp_th in
%      min_channels channels).
%   residual: Channels x samples, the residual after the sliding median (uV).
%
% References:
%   J. A. A. Fairweather, P. Johnston, S. Luo, P. W. Macfarlane, Computer
%   analysis of implanted cardiac pacemaker rhythm, Computers in Cardiology
%   2007;34:193-196, doi:10.1109/CIC.2007.4745454.
%   M. Jennings, B. Devine, S. Luo, P. W. Macfarlane, Enhanced software based
%   detection of implanted cardiac pacemaker stimuli, Computers in Cardiology
%   2009;36:833-836.
%   S. Luo, P. Johnston, W. Hong, Performance study of digital pacer spike
%   detection as sampling rate changes, Computers in Cardiology
%   2008;35:349-352 (cited by Jennings et al. 2009), doi:10.1109/CIC.2008.4749050.
%   AAMI EC11 / IEC 60601-2-25: diagnostic electrocardiographs must indicate
%   pacemaker pulses of 0.1 to 2 ms width (the test ranges of the standards;
%   not a detection rule).
%   GE Healthcare, Marquette 12SL ECG Analysis Program, Physician's Guide,
%   2056246-002C (12SL v23, Rev C, 2019), p. 22 (PDF page index): pacemaker
%   artifact as "large amplitude spikes (greater than 1000 uV) or lower
%   amplitude spikes (greater than 250 uV) that pass further scrutiny".
%
% Revision History:
%   2026: First release in Python (ecg-diagnosis project); MATLAB port,
%       kept in sync with the Python version.
%
% Authors:
%   Reza Sameni, 2026: Python version and MATLAB port
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.amp_th (1,1) double = 250.0
    opts.min_channels (1,1) double = 3
    opts.median_ms (1,1) double = 10.0
    opts.merge_ms (1,1) double = 4.0
    opts.min_median_samples (1,1) double = 3
end
amp_th = opts.amp_th;
min_channels = opts.min_channels;
median_ms = opts.median_ms;
merge_ms = opts.merge_ms;
min_median_samples = opts.min_median_samples;

x = double(x);
if isvector(x), x = x(:).'; end
[n_ch, n] = size(x);
% Odd median length in samples (at least min_median_samples), so the window is centred on the sample.
w = max(min_median_samples, np_round(median_ms * fs / 1000.0));
if mod(w, 2) == 0
    w = w + 1;
end
% Residual after the sliding median: the narrow spikes stand out, the cardiac waves nearly vanish.
residual = x - scipy_median_filter(x, w);
a = abs(residual);
% Within one sample: the largest magnitude of the sample and its two neighbours (the recorder's anti-alias filter
% smears a spike over one or two samples, so the channels may peak one sample apart).
a1 = a;
a1(:, 2:end) = max(a1(:, 2:end), a(:, 1:end-1));
a1(:, 1:end-1) = max(a1(:, 1:end-1), a(:, 2:end));
% A spike instant: above amp_th in at least min_channels channels (all channels when there are fewer).
hits = sum(a1 > amp_th, 1) >= min(min_channels, n_ch);
cand = find(hits);
if isempty(cand)
    spikes = zeros(1, 0); amplitude = zeros(n_ch, 0); extent = zeros(2, 0);
    return
end
% Instants at most merge_ms apart (at least one sample) are one spike; its sample has the largest residual energy
% summed over the channels.
gap = max(1, np_round(merge_ms * fs / 1000.0));
brk = find(diff(cand) > gap);
g_first = cand([1, brk + 1]); % +1: a group starts after each gap
g_last = cand([brk, numel(cand)]);
energy = sum(residual .^ 2, 1);
ns = numel(g_first);
spikes = zeros(1, ns);
for j = 1 : ns
    g = g_first(j) : g_last(j);
    g = g(hits(g)); % the candidate samples of the group
    [~, i] = max(energy(g)); % first occurrence, as numpy argmax
    spikes(j) = g(i);
end
extent = [g_first; g_last];
% Signed amplitude per channel: the residual of largest magnitude within one sample of the spike.
amplitude = zeros(n_ch, ns);
for j = 1 : ns
    s = spikes(j);
    seg = residual(:, max(s - 1, 1) : min(s + 1, n));
    [~, i] = max(abs(seg), [], 2);
    amplitude(:, j) = seg(sub2ind(size(seg), (1 : n_ch).', i));
end
end
