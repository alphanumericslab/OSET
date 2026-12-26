"""
event_snr - Signal-to-noise ratio of synchronous events against an average event template.

Revision History:
    2024: First release (MATLAB events_snr)
    2026: Python port; renamed from events_snr (the MATLAB events_snr remains as a
        deprecated wrapper)
    2026 (v5.1.0): Help: the example is self-contained (it defines its synthetic signal, sampling
        frequency and peak indexes, and imports what it calls) and runs as a doctest.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import movmean, movmedian, var
from oset.generic.events.event_stacker import event_stacker
from oset.generic.events.robust_weighted_average import robust_weighted_average


def event_snr(data, peak_indexes, beat_length, running_avg_len=None):
    """Per-event SNR (dB) against an average event template.

    Estimates the SNR of each event of a quasi-periodic signal (heartbeats of an ECG,
    trials of an evoked potential). The events are stacked around their indexes
    (``event_stacker``), an average event is taken as the clean signal, and the residual
    of each event against it as the noise. The SNR of event k is the ratio, in dB, of the
    variance of the template over time to the variance over time of the residual of
    event k::

        snr[k] = 10 * log10(var(template) / var(stacked[k, :] - template))

    Variances remove the means, so a constant offset of an event (baseline shift) does not
    count as noise. Two templates are used:

    - without ``running_avg_len``, one template for all events: the robust weighted mean
      and the robust weighted median of ``robust_weighted_average`` (inverse
      residual-variance weighting, initialized by the plain mean and the plain median of
      the events, respectively);
    - with ``running_avg_len``, a template per event: the running mean and the running
      median over ``running_avg_len`` consecutive events (centered window, with one more
      event before than after for an even length; shrunk at the first and last events;
      NaNs ignored), which follows slow changes of the event morphology. The signal power
      is then the variance of the running template of each event.

    Parameters
    ----------
    data : array_like
        Signal, vector (1-D, or 2-D with one row or one column). Any amplitude unit.
    peak_indexes : array_like of int
        Event (R-peak) sample indexes (0-based).
    beat_length : int or array_like of 2 ints
        Event window in samples, passed to ``event_stacker``: an odd width (an even width
        is increased by one), or ``[left_wing_len, right_wing_len]`` for a window
        asymmetric around the event.
    running_avg_len : int, optional
        Number of consecutive events in the running mean and median templates; if None
        (default), the robust weighted mean and median over all events are used.

    Returns
    -------
    snr_median, snr_mean : ndarray
        SNR of each event (dB), length N = len(peak_indexes), against the median and mean
        templates (with ``running_avg_len``: against the running median and mean templates
        of each event).
    mean_beat, median_beat : ndarray
        Mean and median templates, length W (the event width); with ``running_avg_len``,
        the plain mean and median over all events, not the running templates used for the
        SNR and residuals. Units of data.
    stacked_beats : ndarray
        N x W stacked events (``event_stacker``). Units of data.
    noise_mean, noise_median : ndarray
        N x W residuals of the events against the mean and median templates (with
        ``running_avg_len``: against the running templates). Units of data.

    Notes
    -----
    - Each template includes the event it is compared with, which lowers the residual and
      raises the SNR when few events are averaged; with a single event, or with
      ``running_avg_len = 1``, the residual is zero and the SNR is +Inf.
    - Events closer to the signal ends than the half-window are zero-padded by
      ``event_stacker``; the padding counts as residual and lowers their SNR.

    Examples
    --------
    Beat-by-beat SNR (dB) over 0.6 s windows centered on the R-peaks, then with running
    templates over 10 beats (a synthetic record of 10 s at 250 Hz with twelve unit pulses as beats):

    >>> import numpy as np
    >>> fs = 250.0  # Hz
    >>> t = np.arange(2500) / fs  # 10 s
    >>> r_peaks = np.arange(100, 2500, 200)  # one beat every 0.8 s (0-based samples)
    >>> ecg = 0.01 * np.sin(2 * np.pi * 7.3 * t)  # a synthetic record (arbitrary units)
    >>> ecg[r_peaks] += 1.0
    >>> from oset.generic.events import event_snr
    >>> snr_md = event_snr(ecg, r_peaks, 2 * round(0.3 * fs) + 1)[0]
    >>> snr_md.shape
    (12,)
    >>> snr_md_running = event_snr(ecg, r_peaks, 2 * round(0.3 * fs) + 1, 10)[0]
    >>> snr_md_running.shape
    (12,)
    """
    # Events stacked as the rows of a matrix, aligned on their indexes
    stacked = event_stacker(data, peak_indexes, beat_length)[0]
    if running_avg_len is None:
        # One robust template for all events; the SNR compares the template power with the
        # residual power of each event
        mean_beat, _, median_beat, _ = robust_weighted_average(stacked)[:4]
        noise_median = stacked - median_beat
        snr_median = 10 * np.log10(var(median_beat) / var(noise_median, axis=1))
        noise_mean = stacked - mean_beat
        snr_mean = 10 * np.log10(var(mean_beat) / var(noise_mean, axis=1))
    else:
        # One template per event: running mean and median across events (axis 0), which
        # follow slow morphology changes
        mean_moving = movmean(stacked, running_avg_len, 1, "omitnan")
        mean_beat = np.mean(stacked, axis=0)
        median_beat = np.median(stacked, axis=0)
        noise_mean = stacked - mean_moving
        snr_mean = 10 * np.log10(var(mean_moving, axis=1) / var(noise_mean, axis=1))
        median_moving = movmedian(stacked, running_avg_len, 1, "omitnan")
        noise_median = stacked - median_moving
        snr_median = 10 * np.log10(var(median_moving, axis=1) / var(noise_median, axis=1))
    return (np.ravel(snr_median), np.ravel(snr_mean), mean_beat, median_beat, stacked,
            noise_mean, noise_median)
