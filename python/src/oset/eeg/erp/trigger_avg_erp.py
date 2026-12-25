"""
trigger_avg_erp - Trigger-averaged ERP time course (band power) of an EEG rhythm around the
movement onset.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    calls baseline_sliding_window_twice and bp_filter_complex_ma (it had local copies of
    BaseLine2 and BPFilter5); onset_time may be a vector (one onset per trial); synch_emg holds
    all the trials; the smoothing windows are an input in seconds; time_vec common to all
    trials; Python port. Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python implementation
    2026: The smoothing windows are an input in seconds (baseline_windows); the default is the
        former 500 samples at 2048 Hz (identical results at 2048 Hz; at other rates the windows
        now cover the same 244 ms). time_vec from trigger_synch is (1, ..., N) / fs, common to
        all trials (was the sample numbers of the last trial / fs)
    2026: Option remove_mean (default False, results unchanged): subtracts the mean of each
        synchronized trial before the band-pass filter

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

References:
    [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and
        functional connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    [2] G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG synchronization and
        desynchronization: basic principles," Clinical Neurophysiology, vol. 110, no. 11,
        pp. 1842-1857, 1999. https://doi.org/10.1016/s1388-2457(99)00141-8

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.eeg.erp.trigger_synch import trigger_synch
from oset.generic.filters.baseline_sliding_window_twice import baseline_sliding_window_twice
from oset.generic.filters.bp_filter_complex_ma import bp_filter_complex_ma

# center frequency and bandwidth (Hz) of each EEG band
BANDS = {"delta": (2.5, 3), "theta": (6, 4), "alpha": (10, 4), "beta": (22, 20), "gamma": (56, 48)}


def trigger_avg_erp(eeg, fs, freq_band, onset_time, duration=None, emg=None, baseline_windows=None,
                    remove_mean=False):
    """Trigger-averaged ERP time course (band power) of an EEG rhythm around the movement onset.

    Estimates the time course of the power of an EEG rhythm around a movement, the usual input
    of the ERD/ERS analysis (erp_quantification) [1, 2]. The trials are aligned on their
    movement onsets (trigger_synch), band-pass filtered in the chosen EEG band
    (bp_filter_complex_ma, order 5), squared (instantaneous power) and averaged over the trials;
    the average is smoothed by two cascaded moving averages (baseline_sliding_window_twice,
    baseline_windows). Averaging the power rather than the signal keeps the activity that is not
    phase-locked to the onset (induced activity), which a plain average of the trials would
    cancel.

    Parameters
    ----------
    eeg : list of array_like
        The trials, each a vector of the EEG channel of interest (any amplitude unit).
    fs : float
        Sampling frequency (Hz); need not be an integer.
    freq_band : {'delta', 'theta', 'alpha', 'beta', 'gamma'}
        EEG band: delta 1-4 Hz, theta 4-8 Hz, alpha 8-12 Hz, beta 12-32 Hz, gamma 32-80 Hz.
    onset_time : array_like
        Onset times (s from the start of each trial), one per trial (see trigger_synch; a NaN
        onset skips its trial).
    duration : float, optional
        Duration kept after the onset (s). Default 2.
    emg : list of array_like, optional
        Trials of the EMG channel of interest, synchronized like eeg (any amplitude unit). Default
        none.
    baseline_windows : float or array_like of 2 floats, optional
        Lengths (s) of the two moving averages that smooth the trial-averaged band power,
        [first, second] (a scalar is used for both). Default [500, 500] / 2048 s, i.e. 244 ms
        each (the 500 samples tuned for 2048 Hz BioSemi data). Converted to round(window * fs)
        samples (MATLAB rounding); each must be positive, finite and cover at least one sample.
    remove_mean : bool, optional
        True to subtract the mean of each synchronized trial before the band-pass filter, so that
        a DC offset of the recording does not produce a filter transient at the start of the
        trials; synch_eeg is returned unchanged. Default False (the trials are filtered as given).

    Returns
    -------
    erp : ndarray
        Smoothed trial-averaged band power, N samples (squared units of eeg).
    synch_eeg : list of ndarray
        Synchronized EEG trials (trigger_synch; units of eeg).
    trigger_time_sec : float
        Onset time on the synchronized axis (s).
    time_vec : ndarray
        Time vector (s) of erp, (1, ..., N) / fs from trigger_synch, common to all trials; the
        onsets sit at time_vec[round(trigger_time_sec * fs) - 1] = trigger_time_sec.
    synch_emg : list of ndarray
        Synchronized EMG trials (units of emg; only returned when emg is given).

    Raises
    ------
    TypeError
        If freq_band is not a string.
    ValueError
        For an unknown band or an invalid baseline_windows.

    Notes
    -----
    The band-pass filter and the moving averages extend over the trial ends: keep the analysis
    window away from the first and last few hundred milliseconds of the synchronized trials. A DC
    offset that is large relative to the rhythm leaks through the start transient of the band-pass
    filter and dominates the first part of erp: remove it before (or with remove_mean=True).

    Examples
    --------
    Beta-band ERD/ERS of 20 trials at 512 Hz, 2 s after the onsets:

    >>> erp, _, t_on, t = trigger_avg_erp(eeg, 512, "beta", onset_time, 2)  # doctest: +SKIP
    """
    if not isinstance(freq_band, str):
        raise TypeError("specified frequency band have to be a string")
    if freq_band not in BANDS:
        raise ValueError("typo in your specified frequency band string")
    L = _window_samples(np.array([500, 500]) / 2048 if baseline_windows is None else baseline_windows,
                        fs, "baseline_windows")
    # align the trials on their onsets
    res = trigger_synch(eeg, fs, onset_time, duration, emg)
    ensemble = res[0]
    if remove_mean:  # a DC offset would leak through the filter transient
        ensemble = ensemble - ensemble.mean(axis=1, keepdims=True)
    f0, bw = BANDS[freq_band]
    # instantaneous band power of every trial, averaged over the trials (keeps the induced
    # activity), then smoothed by two cascaded moving averages
    env = np.mean(bp_filter_complex_ma(ensemble, f0 / fs, bw / fs, 5) ** 2, axis=0)
    erp = np.ravel(baseline_sliding_window_twice(env, L[0], L[1], "mn")[0])
    return (erp,) + res[1:]


def _window_samples(w, fs, name):
    """The two smoothing window lengths in samples: w (seconds) is one length for both windows
    or two lengths, each positive, finite and of at least one sample (else ValueError, name
    labels the input); returns [round(w0 * fs), round(w1 * fs)] (MATLAB rounding)."""
    w = np.ravel(np.asarray(w, dtype=float))
    if w.size not in (1, 2) or not np.all(np.isfinite(w)) or not np.all(w > 0):
        raise ValueError(f"{name} must be one or two positive finite lengths (seconds)")
    if np.any(w * fs < 1):
        raise ValueError(f"{name} is shorter than one sample at fs = {fs:g} Hz")
    return [int(v) for v in mround(w * fs) * np.ones(2)]
