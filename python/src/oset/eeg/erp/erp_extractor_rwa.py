"""
erp_extractor_rwa - Event-related potential (ERP) extraction by robust weighted synchronous
averaging.

Revision History:
    2019: First release
    2024: Added help and documentation
    2026: Python implementation (0-based target indexes)
    2026: A given erp_vertical_offset_fraction is no longer overwritten by the default. Calls
        nsca (renamed from nonstationary_component_analysis; a rank-deficient covariance is
        regularized, results unchanged otherwise)

Authors:
    Reza Sameni, 2019-2026

References:
    [1] J. M. Leski, "Robust weighted averaging," IEEE Transactions on Biomedical Engineering,
        vol. 49, no. 8, pp. 796-804, 2002. https://doi.org/10.1109/TBME.2002.800757
    [2] R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace
        decomposition," IEEE Transactions on Signal Processing, vol. 58, no. 4, pp. 2363-2374,
        2010. https://doi.org/10.1109/tsp.2009.2037353

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

from oset._compat import filtfilt, mround, var
from oset.bss.nonstationary.nsca import nsca
from oset.generic.events.robust_weighted_average import robust_weighted_average
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def _default(params, key, value, verbose, show=True):
    """Set params[key] to value when it is missing, None or empty (the MATLAB isfield/isempty
    test), and print it when verbose and show."""
    if params.get(key) is None or (hasattr(params[key], "__len__") and len(params[key]) == 0):
        params[key] = value
        if verbose and show:
            print(f"params.{key} = {value}")


def erp_extractor_rwa(data, fs, target_indexes, erp_wlen, params=None):
    """Event-related potential (ERP) extraction by robust weighted synchronous averaging.

    ERPs are small (a few uV) responses buried in the ongoing EEG; they are recovered by aligning
    the trials on the event triggers and averaging them (synchronous averaging), which attenuates
    the background EEG assumed uncorrelated with the events. The plain mean gives the same weight
    to every trial, so a few noisy or artifact-laden trials can dominate it. Robust weighted
    averaging (RWA) weights each trial by the inverse of its residual variance around the mean of
    the trials (robust_weighted_average) [1]; the robust weighted median (RWMD) takes the
    residuals around the median instead, which is less sensitive to outlying trials. Processing
    steps:

    1. Baseline removal per channel (baseline_filter): none, the mean ('DC'), a moving median
       followed by a moving average ('MDMN', baseline_wlen1 and baseline_wlen2 seconds), or a
       zero-phase single-pole lowpass at hp_cuttoff Hz ('SINGLE-ORDER-IIR'); the baseline is
       subtracted, i.e. the EEG is high-pass filtered.
    2. Optional enhancement: a zero-phase filter (filtfilt of enhancer_filt_b, enhancer_filt_a)
       and/or nonstationary component analysis (NSCA): the multichannel EEG is projected onto
       its nsca_max_components components of largest energy inside the ERP windows (trigger to
       trigger + erp_wlen - 1) relative to the whole record (nsca), which keeps the
       event-related subspace [2].
    3. Stacking: the erp_wlen samples from each trigger, per channel and trial, optionally
       offset-aligned (erp_vertical_offset_alignment: the mean of the window, or of its first
       fraction, is subtracted).
    4. Averaging over the trials: RWA, mean, RWMD, median and variance.

    Parameters
    ----------
    data : array_like
        EEG, channels x samples (any amplitude unit, e.g. uV).
    fs : float
        Sampling frequency (Hz).
    target_indexes : array_like of int
        Sample indexes (0-based) of the event triggers; each ERP window starts at its trigger.
    erp_wlen : int
        Length of the ERP window (samples).
    params : dict, optional
        Options; a missing, None or empty entry takes its default (printed when verbose, except
        erp_vertical_offset_fraction):

        - verbose: print the defaults used (default True);
        - plot_results: plot the signals and the ERPs of every channel (default False);
        - plots_per_figure: channels per figure of the signal plots (default 4);
        - baseline_filter: 'NONE', 'DC' (default), 'MDMN' or 'SINGLE-ORDER-IIR';
        - baseline_wlen1, baseline_wlen2: moving median and moving average window lengths of
          'MDMN' (s; defaults 0.3 and 0.45);
        - hp_cuttoff: cutoff frequency of 'SINGLE-ORDER-IIR' (Hz; default 0.5);
        - enhancer_filter: apply the filter enhancer_filt_b, enhancer_filt_a (both required
          then) forward and backward (default False);
        - enhancer_nsca: apply the NSCA enhancement (default False), with nsca_max_components
          components kept (default 1);
        - erp_vertical_offset_alignment: 'NONE' (default), 'ZERO-MEAN' (subtract the mean of
          each trial's window) or 'ZERO-MEAN-FRACTION' (subtract the mean of its first
          ceil(erp_vertical_offset_fraction * erp_wlen) samples, a pre-response baseline);
        - erp_vertical_offset_fraction: fraction of the window of 'ZERO-MEAN-FRACTION'
          (default 0.1).

    Returns
    -------
    erps_rwa : ndarray
        Robust weighted average of the trials, channels x erp_wlen (units of data).
    erps_mean : ndarray
        Mean of the trials, channels x erp_wlen (units of data).
    erps_rwmd : ndarray
        Robust weighted median of the trials, channels x erp_wlen (units of data).
    erps_median : ndarray
        Median of the trials, channels x erp_wlen (units of data).
    erps_var : ndarray
        Variance of the trials (normalized by trials - 1; 0 for one trial), channels x erp_wlen
        (squared units of data).
    stacked_targets : ndarray
        Aligned trials, channels x trials x erp_wlen (units of data).

    Raises
    ------
    ValueError
        For an unknown baseline_filter or erp_vertical_offset_alignment, or a missing enhancer
        filter.

    Notes
    -----
    - A window that runs past the end of the data is zero-padded, and the zeros enter the
      averages of its last samples.
    - The NSCA enhancement mixes the channels: the ERPs are then those of the dominant
      event-related subspace, not of the individual channels.

    Examples
    --------
    ERPs of 8 EEG channels (fs = 256 Hz) at the stimulus samples stim_idx, 0.8-s windows, mean
    baseline removed, silent:

    >>> prm = {"verbose": False, "baseline_filter": "DC"}
    >>> erp_rwa, erp_mean, *_ = erp_extractor_rwa(eeg, 256, stim_idx, round(0.8 * 256),
    ...                                           prm)  # doctest: +SKIP
    """
    # options: the given entries, and the defaults of the missing or empty ones
    params = dict(params or {})
    _default(params, "verbose", True, False)
    verbose = params["verbose"]
    if verbose:
        print("displaying all default parameters in verbose mode; set params.verbose=false for silent mode")
    _default(params, "plot_results", False, verbose)
    _default(params, "plots_per_figure", 4, verbose)
    _default(params, "baseline_filter", "DC", verbose)
    if params["baseline_filter"] == "MDMN":
        _default(params, "baseline_wlen1", 0.3, verbose)
        _default(params, "baseline_wlen2", 0.45, verbose)
        wlen1 = int(mround(params["baseline_wlen1"] * fs))
        wlen2 = int(mround(params["baseline_wlen2"] * fs))
    elif params["baseline_filter"] == "SINGLE-ORDER-IIR":
        _default(params, "hp_cuttoff", 0.5, verbose)
    _default(params, "enhancer_filter", False, verbose)
    if params["enhancer_filter"]:
        for k in ("enhancer_filt_b", "enhancer_filt_a"):
            if params.get(k) is None or np.size(params[k]) == 0:
                raise ValueError(f"params.{k} is required when params.enhancer_filter is true")
    _default(params, "enhancer_nsca", False, verbose)
    if params["enhancer_nsca"]:
        _default(params, "nsca_max_components", 1, verbose)
    _default(params, "erp_vertical_offset_alignment", "NONE", verbose)
    if params["erp_vertical_offset_alignment"] == "ZERO-MEAN-FRACTION":
        _default(params, "erp_vertical_offset_fraction", 0.1, verbose, show=False)

    data = np.atleast_2d(np.asarray(data, dtype=float))
    num_ch, sig_len = data.shape
    target_indexes = np.asarray(target_indexes, dtype=int).ravel()
    erp_wlen = int(erp_wlen)

    # baseline (low-frequency trend) of every channel, subtracted from the data
    bf = params["baseline_filter"]
    if bf == "NONE":
        baseline = np.zeros_like(data)
    elif bf == "DC":
        baseline = np.repeat(np.mean(data, axis=1, keepdims=True), sig_len, axis=1)
    elif bf == "MDMN":
        baseline = baseline_sliding_window(baseline_sliding_window(data, wlen1, "md"), wlen2, "mn")
    elif bf == "SINGLE-ORDER-IIR":
        baseline = lp_filter_zero_phase(data, params["hp_cuttoff"] / fs)
    else:  # MATLAB leaves the baseline undefined
        raise ValueError(f"Undefined baseline filter {bf}")
    detrended = data - baseline
    # optional zero-phase enhancement filter
    den = (filtfilt(np.ravel(params["enhancer_filt_b"]), np.ravel(params["enhancer_filt_a"]),
                    detrended, axis=1) if params["enhancer_filter"] else detrended)
    # optional NSCA enhancement: the components of largest energy inside the ERP windows (trigger
    # to trigger + erp_wlen - 1, marked by a moving sum of the trigger pulses) relative to the
    # whole record; the data are rebuilt from the first nsca_max_components of them
    if params["enhancer_nsca"]:
        spikes = np.zeros(sig_len)
        spikes[target_indexes] = 1
        pulse = np.flatnonzero(lfilter(np.ones(erp_wlen), [1.0], spikes) > 0)
        y, _, A, *_ = nsca(den, pulse, np.arange(sig_len))
        m = int(params["nsca_max_components"])
        den = A[:, :m] @ y[:m]

    # stack the ERP windows (channels x trials x erp_wlen); a window past the end of the data is
    # zero-padded; optional removal of each window's offset
    stacked = np.zeros((num_ch, len(target_indexes), erp_wlen))
    for k, start in enumerate(target_indexes):
        segment = den[:, start:min(start + erp_wlen, sig_len)]
        mode = params["erp_vertical_offset_alignment"]
        if mode == "NONE":
            mn = 0.0
        elif mode == "ZERO-MEAN":
            mn = np.mean(segment, axis=1, keepdims=True)
        elif mode == "ZERO-MEAN-FRACTION":
            n = int(np.ceil(params["erp_vertical_offset_fraction"] * erp_wlen))
            mn = np.mean(segment[:, :n], axis=1, keepdims=True)
        else:
            raise ValueError("Undefined vertical offset alignment method")
        stacked[:, k, :segment.shape[1]] = segment - mn

    # trial statistics per channel: robust weighted average and median, mean, median, variance
    shape = (num_ch, erp_wlen)
    erps_mean, erps_median, erps_var = np.zeros(shape), np.zeros(shape), np.zeros(shape)
    erps_rwa, erps_rwmd = np.zeros(shape), np.zeros(shape)
    for ch in range(num_ch):
        block = stacked[ch]
        rwa = robust_weighted_average(block)
        erps_rwa[ch], erps_rwmd[ch] = rwa[0], rwa[2]
        erps_mean[ch] = np.mean(block, axis=0)
        erps_median[ch] = np.median(block, axis=0)
        erps_var[ch] = var(block, axis=0)

    if params["plot_results"]:
        _plot(data, detrended, baseline, den, stacked, erps_mean, erps_median, erps_rwa, erps_rwmd,
              fs, params["plots_per_figure"])
    return erps_rwa, erps_mean, erps_rwmd, erps_median, erps_var, stacked


def _plot(data, detrended, baseline, den, stacked, mean, median, rwa, rwmd, fs, per_fig):
    """Plot every channel before and after the baseline removal and enhancement (per_fig
    channels per figure), then the stacked trials of every channel with their mean, median, RWA
    and RWMD, as in MATLAB."""
    t = np.arange(data.shape[1]) / fs
    for i in range(data.shape[0]):
        if i % per_fig == 0:
            plt.figure()
        plt.subplot(per_fig, 1, i % per_fig + 1)
        plt.plot(t, data[i], "b")
        plt.plot(t, detrended[i], "m")
        plt.plot(t, baseline[i], "g")
        plt.plot(t, den[i], "r")
        plt.ylabel(str(i + 1))
        plt.grid(True)
        if i % per_fig == 0:
            plt.title("Noisy vs. Denoised")
        if i % per_fig == per_fig - 1:
            plt.xlabel("time(s)")
    tt = np.arange(stacked.shape[2]) / fs
    for i in range(data.shape[0]):
        plt.figure()
        plt.plot(tt, stacked[i].T, color=(1, 0.6, 0.6))
        h = [plt.plot(tt, v[i], s, linewidth=2)[0]
             for v, s in ((mean, "k:"), (median, "k.-"), (rwa, "k--"), (rwmd, "k"))]
        plt.legend(h, ["Mean", "Median", "RWA", "RWMD"])
        plt.grid(True)
        plt.title(f"Channel {i + 1}")
