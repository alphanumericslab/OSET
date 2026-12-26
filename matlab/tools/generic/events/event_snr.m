function [snr_median, snr_mean, mean_beat, median_beat, stacked_beats, noise_mean, noise_median] = event_snr(data, peak_indexes, beat_length, running_avg_len)
% event_snr - Signal-to-noise ratio of synchronous events against an average event template.
%
%   Estimates the SNR of each event of a quasi-periodic signal (heartbeats
%   of an ECG, trials of an evoked potential). The events are stacked
%   around their indexes (event_stacker), an average event is taken as the
%   clean signal, and the residual of each event against it as the noise.
%   The SNR of event k is the ratio, in dB, of the variance of the template
%   over time to the variance over time of the residual of event k:
%
%       snr(k) = 10*log10( var(template) / var(stacked(k, :) - template) )
%
%   Variances remove the means, so a constant offset of an event (baseline
%   shift) does not count as noise. Two templates are used:
%   - without running_avg_len, one template for all events: the robust
%     weighted mean and the robust weighted median of robust_weighted_average
%     (inverse residual-variance weighting, initialized by the plain mean
%     and the plain median of the events, respectively);
%   - with running_avg_len, a template per event: the running mean and the
%     running median over running_avg_len consecutive events (centered
%     window, with one more event before than after for an even length;
%     shrunk at the first and last events; NaNs ignored), which follows
%     slow changes of the event morphology. The signal power is
%     then the variance of the running template of each event.
%
% Syntax:
%   [snr_median, snr_mean, mean_beat, median_beat, stacked_beats, noise_mean, noise_median] = ...
%       event_snr(data, peak_indexes, beat_length)
%   [...] = event_snr(data, peak_indexes, beat_length, running_avg_len)
%
% Inputs:
%   data: Signal, vector (row or column). Any amplitude unit.
%   peak_indexes: Vector of event (R-peak) sample indexes (1-based).
%   beat_length: Event window in samples, passed to event_stacker: an odd
%       width (an even width is increased by one), or [left_wing_len,
%       right_wing_len] for a window asymmetric around the event.
%   running_avg_len (optional): Number of consecutive events in the running
%       mean and median templates; if omitted, the robust weighted mean and
%       median over all events are used.
%
% Outputs:
%   snr_median, snr_mean: 1 x N SNR of each event (dB), N =
%       length(peak_indexes), against the median and mean templates (with
%       running_avg_len: against the running median and mean templates of
%       each event).
%   mean_beat, median_beat: 1 x W mean and median templates (W the event
%       width); with running_avg_len, the plain mean and median over all
%       events, not the running templates used for the SNR and residuals. Units of data.
%   stacked_beats: N x W stacked events (event_stacker). Units of data.
%   noise_mean, noise_median: N x W residuals of the events against the
%       mean and median templates (with running_avg_len: against the running
%       templates). Units of data.
%
% Notes:
%   - Each template includes the event it is compared with, which lowers
%     the residual and raises the SNR when few events are averaged; with a
%     single event, or with running_avg_len = 1, the residual is zero and
%     the SNR is +Inf.
%   - Events closer to the signal ends than the half-window are zero-padded
%     by event_stacker; the padding counts as residual and lowers their SNR.
%
% Example:
%   % Beat-by-beat SNR of an ECG over 0.6 s windows centered on the R-peaks:
%   snr_md = event_snr(ecg, r_peaks, 2*round(0.3*fs) + 1);
%   % Same with running templates over 10 beats:
%   snr_md_running = event_snr(ecg, r_peaks, 2*round(0.3*fs) + 1, 10);
%
% Revision History:
%   2024: First release (events_snr)
%   2026: Help added; renamed from events_snr (events_snr remains as a
%       deprecated wrapper)
%
% Authors:
%   Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Events stacked as the rows of a matrix, aligned on their indexes
stacked_beats = event_stacker(data, peak_indexes, beat_length);

if nargin <= 3
    % One robust template for all events; the SNR compares the template
    % power with the residual power of each event
    [mean_beat, ~, median_beat, ~] = robust_weighted_average(stacked_beats);

    noise_median = stacked_beats - median_beat;
    snr_median = 10*log10(var(median_beat) ./ var(noise_median, [], 2));

    noise_mean = stacked_beats - mean_beat;
    snr_mean = 10*log10(var(mean_beat) ./ var(noise_mean, [], 2));

else
    % One template per event: running mean and median across events
    % (dimension 1), which follow slow morphology changes
    mean_beat_moving = movmean(stacked_beats, running_avg_len, 1, "omitnan");
    mean_beat = mean(stacked_beats, 1);
    median_beat = median(stacked_beats, 1);

    noise_mean = stacked_beats - mean_beat_moving;
    snr_mean = 10*log10(var(mean_beat_moving, [], 2) ./ var(noise_mean, [], 2));

    median_beat_moving = movmedian(stacked_beats, running_avg_len, 1, "omitnan");
    noise_median = stacked_beats - median_beat_moving;
    snr_median = 10*log10(var(median_beat_moving, [], 2) ./ var(noise_median, [], 2));
end

snr_mean = snr_mean(:)';
snr_median = snr_median(:)';
