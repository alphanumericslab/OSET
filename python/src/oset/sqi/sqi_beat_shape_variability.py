"""
sqi_beat_shape_variability - Signal quality index from the beat-to-beat consistency of the ECG
beat shape.

Revision History:
    2009: First release
    2023: Added other modes and merged with deprecated versions ChannelIndex9 and
          ChannelIndex14
    2026: plot_results is read from its own argument (it was read from ranking_mode);
          EventStacker replaced by event_stacker (same computation)
    2026: Python port (Reza Sameni; 0-based ranks)
    2026: AVG_BEAT_* methods: beat_width is the full beat width, as in STACKED_BEAT_EIG (half-window
          (beat_width - 1)/2; it was passed as the half-window, so each averaged beat spanned two RR
          intervals)
    2026 (v5.1.0): A flat channel (e.g. all zeros), a channel with a NaN sample or with fewer than
          two detected R peaks gets a NaN index and is ranked last in either ranking mode (the
          call raised an error)

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import mround, std
from oset.ecg.beats.avg_beat_calculator import avg_beat_calculator
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.generic.events.event_stacker import event_stacker
from oset.sqi._common import as_matrix, check_ranking_mode, rank_nan_last

METHODS = ("STACKED_BEAT_EIG", "AVG_BEAT_MAX", "AVG_BEAT_MAX_PEAK_ALIGNED", "AVG_BEAT_VAR",
           "AVG_BEAT_VAR_PEAK_ALIGNED")


def sqi_beat_shape_variability(x, ff, fs, method=None, num_peak_det_itr=None, beat_width=None,
                               ranking_mode=None, plot_results=None):
    """Beat shape variability signal quality index of each channel.

    The R peaks of each channel are detected (peak_det_local_search, with the rough heart rate
    ``ff``), the beats are cut around them, and the index measures how well a single beat shape
    explains all the beats. A clean ECG channel repeats almost the same waveform beat after beat;
    noise, artifacts and wrong peak detections make the beats differ. Higher values indicate better
    channels, so the default ranking is 'descend' (best channel first). The method selects the
    measure:

    - 'STACKED_BEAT_EIG' (default): the beats (``beat_width`` samples centered on each R peak,
      event_stacker) are the rows of a matrix B; the index is the share of the leading eigenvalue
      of B B^T in the sum of its eigenvalues, i.e. the fraction of the stacked-beat energy captured
      by one beat shape (between 1/number of beats and 1).
    - 'AVG_BEAT_MAX': the mean and standard deviation of the beats (avg_beat_calculator) are
      computed; the index is the peak absolute amplitude of the mean beat over the mean
      beat-to-beat standard deviation (an ensemble signal-to-noise ratio).
    - 'AVG_BEAT_VAR': as 'AVG_BEAT_MAX' with the standard deviation of the mean beat over its
      samples in the numerator.
    - 'AVG_BEAT_MAX_PEAK_ALIGNED', 'AVG_BEAT_VAR_PEAK_ALIGNED': as above on the channel normalized
      to unit variance, each beat offset by its R-peak value before averaging (avg_beat_calculator
      'peak'), so that R-peak amplitude changes do not count as shape variability.

    ``beat_width`` is the full beat width in every method: the avg_beat_calculator methods use the
    half-window (beat_width - 1)/2 on each side of the R peak, so that with the default (the mean RR
    interval) every method averages windows of one RR interval centered on the R peak.

    Parameters
    ----------
    x : array_like
        Multichannel ECG (channels x samples; any amplitude unit: the index does not depend on it);
        each channel is made zero-mean. A 1-D array is one
        channel.
    ff : float
        Rough heart rate (Hz), e.g. 72/60 = 1.2 for 72 beats per minute.
    fs : float
        Sampling frequency (Hz).
    method : str, optional
        'STACKED_BEAT_EIG' (default), 'AVG_BEAT_MAX', 'AVG_BEAT_MAX_PEAK_ALIGNED', 'AVG_BEAT_VAR'
        or 'AVG_BEAT_VAR_PEAK_ALIGNED' (see above).
    num_peak_det_itr : int, optional
        Iterations of peak_det_local_search. Default 1.
    beat_width : int, optional
        Beat width (samples), an odd integer; an even value is increased by one with a warning.
        Default: the mean RR interval of each channel, made odd.
    ranking_mode : {'ascend', 'descend'}, optional
        Order of ``rank``. Default 'descend'.
    plot_results : bool, optional
        Plot each channel with its detected R peaks (one figure per channel). Default False.

    Returns
    -------
    index : ndarray
        Signal quality index of each channel (unitless). NaN for a channel on which the index is
        undefined: a flat channel (zero energy after mean removal, e.g. all zeros), a channel
        with a NaN sample, or one on which fewer than two R peaks are found.
    rank : ndarray of int
        0-based channel numbers sorted by index in ``ranking_mode``; the channels with a NaN index
        are last in either order.
    """
    method = method or "STACKED_BEAT_EIG"
    if method not in METHODS:
        raise ValueError("Undefined method")
    num_peak_det_itr = 1 if num_peak_det_itr is None else num_peak_det_itr
    beat_width_auto = beat_width is None
    if not beat_width_auto and beat_width % 2 == 0:
        beat_width = beat_width + 1
        warnings.warn("beat_width must be an odd integer. updated to the next odd number.",
                      stacklevel=2)
    ranking_mode = check_ranking_mode(ranking_mode, "descend")
    x = as_matrix(x)
    # Remove the channel means, so that the beat shapes are measured about zero
    x = x - np.mean(x, axis=1, keepdims=True)
    index = np.zeros(x.shape[0])
    for i in range(x.shape[0]):
        # A flat channel (no energy about its mean) or a NaN sample: no beat shape to measure
        if not np.sum(x[i] ** 2) > 0:
            index[i] = np.nan
            continue
        # R peaks of this channel; the beat width follows its own mean RR interval unless given
        peaks, peak_indexes = peak_det_local_search(x[i], ff / fs, None, num_peak_det_itr)
        # Fewer than two R peaks: no RR interval and no beat-to-beat variability
        if len(peak_indexes) < 2:
            index[i] = np.nan
            continue
        if beat_width_auto:
            beat_width = int(mround(np.mean(np.diff(peak_indexes))))
            if beat_width % 2 == 0:
                beat_width += 1
        if method == "STACKED_BEAT_EIG":
            # Share of the stacked-beat energy in the leading eigenvector (one common beat shape)
            stacked, _ = event_stacker(x[i], peak_indexes, beat_width)
            eigs = np.sort(np.linalg.eigvalsh(stacked @ stacked.T))[::-1]
            index[i] = eigs[0] / np.sum(eigs)
        elif method in METHODS:
            # Mean-beat amplitude (peak, or spread over its samples) over the mean beat-to-beat
            # standard deviation; the PEAK_ALIGNED variants use the unit-variance channel and
            # offset each beat by its R-peak value
            xn = x[i] - np.mean(x[i])
            if method.endswith("PEAK_ALIGNED"):
                xn = (x[i] - np.mean(x[i])) / std(x[i])
            beat_avg, beat_std = avg_beat_calculator(
                xn, peaks, (beat_width - 1) // 2, "peak" if method.endswith("PEAK_ALIGNED") else "none")
            num = np.max(np.abs(beat_avg)) if method.startswith("AVG_BEAT_MAX") else std(beat_avg)
            index[i] = num / np.mean(beat_std)
        else:
            raise ValueError("Undefined method")
        if plot_results:
            tt = np.arange(x.shape[1]) / fs
            plt.figure()
            plt.plot(tt, x[i])
            plt.plot(tt[peak_indexes], x[i, peak_indexes], "ro", markersize=14)
            plt.grid(True)
            plt.xlabel("time(s)")
            plt.ylabel("Amplitude")
            plt.title(f"channel #{i + 1}")
    # Rank the channels by their index
    # (an undefined, NaN, index is ranked last in either order)
    return index, rank_nan_last(index, ranking_mode)
