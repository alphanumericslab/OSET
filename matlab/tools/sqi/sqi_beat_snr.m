function [snr_db, n_beats] = sqi_beat_snr(x, peaks, fs, opts)
% sqi_beat_snr - Signal quality index: signal-to-noise ratio (dB) of the ensemble of beats of each channel, with the beats given.
%
%   The beats of each channel (windows of pre_ms before to post_ms after the
%   given R peaks) are stacked and each beat is taken about its own mean. The
%   mean beat is the signal and the deviation of each beat from it is the
%   noise. With N beats,
%     P_noise  = sum of the squared deviations / ((N - 1) x window samples),
%     P_signal = mean power of the mean beat - P_noise / N,
%     SNR      = 10 log10(P_signal / P_noise).
%   The N - 1 corrects for the mean beat being estimated from the same beats,
%   and P_noise / N is the noise power that remains in a mean of N beats
%   (ensemble averaging lowers uncorrelated noise power as 1/N), so both
%   estimates are unbiased for noise that is not locked to the beats.
%
%   Higher is better. Noise that is not locked to the beats (muscle
%   artifact, mains, baseline wander left after filtering, electrode motion)
%   lowers the index, and so does beat-to-beat variability of the waveform
%   itself (e.g. respiration, alternans), which is why the beats of one
%   dominant shape should be passed. Unlike the ranking indexes of the sqi
%   folder, the index takes the R peaks from the caller (one set for all
%   channels) and is on an absolute scale (dB).
%
% Syntax:
%   [snr_db, n_beats] = sqi_beat_snr(x, peaks, fs)
%   [snr_db, n_beats] = sqi_beat_snr(..., Name=Value)
%
% Inputs:
%   x: Channels x samples, baseline wander removed; a vector (any
%      orientation) is one channel. Any amplitude unit: the SNR does not
%      depend on it.
%   peaks: 1-based R-peak samples of the beats to use (e.g. the beats of the
%      dominant shape), any orientation; non-integer values are truncated.
%      Beats whose window leaves the signal are skipped.
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   pre_ms: Window of each beat before its R peak (ms). Default: 250
%   post_ms: Window of each beat after its R peak (ms). Default: 450
%
% Outputs:
%   snr_db: Channels x 1, the SNR in dB; NaN with fewer than 3 beats (or for
%      identical beats without power), -Inf when the mean beat carries no power
%      above the noise, +Inf for identical beats with power.
%   n_beats: Number of beats used.
%
% References:
%   G. D. Clifford, J. Behar, Q. Li, I. Rezek, Signal quality indices and data
%   fusion for determining clinical acceptability of electrocardiograms,
%   Physiological Measurement 2012;33(9):1419-1433,
%   doi:10.1088/0967-3334/33/9/1419 (beat-based signal quality indices of the
%   12-lead ECG).
%   L. Sornmo, P. Laguna, Bioelectrical Signal Processing in Cardiac and
%   Neurological Applications, Elsevier 2005, chapter 4 (ensemble averaging:
%   the noise power of a mean of N beats falls as 1/N).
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
    peaks {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.pre_ms (1,1) double = 250.0
    opts.post_ms (1,1) double = 450.0
end
pre_ms = opts.pre_ms;
post_ms = opts.post_ms;

x = double(x);
if isvector(x), x = x(:).'; end
[n_ch, n] = size(x);
% Beat window in samples; beats whose window leaves the record are dropped.
pre = np_round(pre_ms * fs / 1000.0);
post = np_round(post_ms * fs / 1000.0);
pk = fix(double(peaks(:))); % column: one beat per row
pk = pk(pk - pre >= 1 & pk + post <= n);
nb = numel(pk);
n_beats = nb;
snr_db = nan(n_ch, 1);
% Fewer than 3 beats: no SNR (NaN).
if nb < 3
    return
end
% Beats x window-samples index matrix, one row per beat.
idx = pk + (-pre : post);
for c = 1 : n_ch
    xc = x(c, :);
    b = reshape(xc(idx), size(idx));
    % Each beat is taken about its own mean, so an offset between beats does not count as noise.
    b = b - mean(b, 2);
    % Signal: the mean beat. Noise: the deviations from it; their power is divided by N - 1 (not N), since the
    % mean beat is estimated from the same N beats.
    m = mean(b, 1);
    p_noise = sum((b - m) .^ 2, 'all') / ((nb - 1) * size(b, 2));
    % The mean of N beats still carries P_noise / N of noise power; it is subtracted from the mean beat's power.
    p_sig = mean(m .^ 2) - p_noise / nb;
    % Identical beats: +inf when they carry power, NaN when they are flat. No signal power above the noise: -inf.
    if p_noise == 0
        if p_sig > 0
            snr_db(c) = Inf;
        else
            snr_db(c) = NaN;
        end
    elseif p_sig <= 0
        snr_db(c) = -Inf;
    else
        snr_db(c) = 10.0 * log10(p_sig / p_noise);
    end
end
end
