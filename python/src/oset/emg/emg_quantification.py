"""
emg_quantification - EMG quantification: ECG removal, onset synchronization and averaged
rectified EMG of all trials.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    calls baseline_sliding_window_twice (it had a local copy of BaseLine2); typos that made
    every call fail fixed; the smoothing windows are inputs in seconds (defaults: the former
    samples at 2048 Hz); a trial with a NaN onset is skipped; a single trial, non-integer
    duration*fs and column-vector trials handled; Python port. Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python implementation
    2026: One onset per trial is required (a single trial, with a scalar onset, was rejected)
    2026: round(duration * fs) samples after the onset, as in MATLAB
    2026: A trial with a NaN onset (from emg_onset) is skipped with a warning; an error if none
        remains (was an int(nan) error)
    2026: Smoothing windows are inputs in seconds (ecg_baseline_windows,
        envelope_baseline_windows); the defaults are the former 20/40 and 200/200 samples at
        2048 Hz (identical results at 2048 Hz; at other rates the windows now cover the same
        durations)
    2026 (v5.1.0): A trial that ends before its onset + duration raises ValueError naming the
        trial (the trials were cut short without a message, or np.vstack failed), as the MATLAB
        error emg_quantification:shortTrial. Help: the ECG removal subtracts the 1-30 Hz
        component, EMG content included (the help said that the low-frequency EMG is kept)

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
from scipy.signal import ellip

from oset._compat import filtfilt, mround
from oset.generic.filters.baseline_sliding_window_twice import baseline_sliding_window_twice


def emg_quantification(emg_data, fs, emg_onset_sampl, duration=None, ecg_baseline_windows=None,
                       envelope_baseline_windows=None):
    """EMG quantification: ECG removal, onset synchronization and averaged rectified EMG.

    Quantifies the EMG of an active muscle over repeated trials of a motor task, following the
    usual steps of EMG quantification (Ricamato and Hidler, 2005):

    1. ECG removal: the ECG that contaminates the EMG (e.g. trunk or shoulder muscles) is removed
       with the 1-30 Hz band, where most of the ECG power lies. Each trial is band-pass filtered
       in 1-30 Hz (elliptic, 2nd-order prototype, i.e. a 4th-order band-pass, 0.1 dB pass-band
       ripple, 50 dB stop-band attenuation, applied forward-backward for zero phase), then
       smoothed by two cascaded moving averages (ecg_baseline_windows), and this band-limited
       component (the ECG estimate) is subtracted from the trial. The subtraction acts as a
       zero-phase 1-30 Hz band-stop: the EMG content of that band is removed with the ECG (an
       ECG-free signal loses nearly all of its power below 10 Hz and most of it up to 25 Hz),
       and the content above about 40 Hz is kept unchanged.
    2. Synchronization: the trials after the ECG removal are aligned on their movement onsets. With m the
       earliest onset (MATLAB sample number, i.e. 0-based onset + 1), each trial keeps the m
       samples up to and including its onset and round(duration * fs) samples after it, so the
       onset of every trial falls on index m - 1 of the synchronized trials.
    3. Averaging: the synchronized trials are full-wave rectified (abs) and averaged over the
       trials.
    4. Envelope: the average is smoothed by two cascaded moving averages
       (envelope_baseline_windows); the result is the quantified EMG, whose peak (activation
       strength) and slope after the onset (activation speed) are typical measures.

    Parameters
    ----------
    emg_data : list of array_like
        EMG of each trial, one channel per trial (any vector orientation; raveled; any amplitude
        unit), e.g. the emg_data output of emg_trials_from_bdf (ADC units).
    fs : float
        Sampling frequency (Hz); need not be an integer.
    emg_onset_sampl : array_like
        Movement onset sample of each trial (0-based, e.g. from emg_onset or emg_trials_from_bdf),
        one per trial. A trial with a NaN onset (no onset found by emg_onset) is skipped with a
        warning naming it (trial numbers from 1, as in MATLAB); if no trial has an onset,
        ValueError is raised. Every trial with an onset must have at least round(duration * fs)
        samples after it: a shorter trial raises ValueError naming the trial (numbered from 1),
        its length and the samples needed (it is not cut short or padded).
    duration : float, optional
        Duration of the signal kept after the onset (seconds; default 2); round(duration * fs)
        samples are kept (MATLAB rounding).
    ecg_baseline_windows : float or array_like of 2 floats, optional
        Lengths (seconds) of the two moving averages that smooth the 1-30 Hz ECG estimate,
        [first, second] (a scalar is used for both) (default [20, 40] / 2048 s, i.e. 9.8 and
        19.5 ms, the 20 and 40 samples tuned for 2048 Hz BioSemi data).
    envelope_baseline_windows : float or array_like of 2 floats, optional
        Lengths (seconds) of the two moving averages that smooth the averaged rectified EMG,
        [first, second] (a scalar is used for both) (default [200, 200] / 2048 s, i.e. 97.7 ms
        each).

    The windows are converted to round(window * fs) samples (MATLAB rounding); a window must be
    positive, finite and cover at least one sample (window * fs >= 1), else ValueError.

    Returns
    -------
    emg_quant : ndarray
        Quantified EMG, the smoothed average of the rectified synchronized trials
        (m + round(duration * fs) samples, same units as emg_data).
    synch_emg2 : ndarray
        ECG-free EMG trials synchronized on the movement onset (trials x samples; the trials with
        an onset, in their order; units of emg_data); the onset is on index m - 1.
    ecg_estimate2_bl : list of ndarray
        ECG estimate of each trial, i.e. the smoothed 1-30 Hz component that step 1 subtracts
        (all trials, also those skipped for a NaN onset; units of emg_data). It holds the ECG
        and whatever else the trial contains in that band.
    time_vec : ndarray
        Time vector (seconds) of emg_quant and synch_emg2, (1..L) / fs for L samples, as in
        MATLAB; the onset is at m / fs.

    Notes
    -----
    The original user guide (Mahalingam and Seraj 2019, Sec. 2.2.7) describes the ECG estimate as
    "LPF+MF" (the 1-30 Hz filter, then a median filter), while the original code, and this
    function, smooth it with two cascaded moving averages (ecg_baseline_windows).

    References
    ----------
    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

    A. L. Ricamato and J. M. Hidler, "Quantification of the dynamic properties of EMG patterns
    during gait," Journal of Electromyography and Kinesiology, vol. 15, no. 4, pp. 384-392, 2005,
    doi:10.1016/j.jelekin.2004.10.003.

    Examples
    --------
    Trials read from BioSemi files and their onsets, then 2 s after the onset.

    >>> from oset.emg.emg_trials_from_bdf import emg_trials_from_bdf
    >>> _, emg_data, fs, onsets, _ = emg_trials_from_bdf(
    ...     10, 64, 64, 0, "trial_%d.bdf")  # doctest: +SKIP
    >>> emg_quant, _, _, time_vec = emg_quantification(emg_data, fs, onsets, 2)  # doctest: +SKIP
    """
    # Inputs and defaults; smoothing windows in seconds, the defaults are the sample counts
    # tuned for 2048 Hz BioSemi data
    duration = 2 if duration is None else duration
    if not (np.isscalar(fs) and np.isscalar(duration)):
        raise ValueError("sampling frequency and duration have to be scalars")
    L_ecg = _window_samples(np.array([20, 40]) / 2048 if ecg_baseline_windows is None
                            else ecg_baseline_windows, fs, "ecg_baseline_windows")
    L_env = _window_samples(np.array([200, 200]) / 2048 if envelope_baseline_windows is None
                            else envelope_baseline_windows, fs, "envelope_baseline_windows")
    if not isinstance(emg_data, (list, tuple)):
        raise TypeError("input EMG data needs to be stored in a list (one array per trial)")
    onset = np.atleast_1d(np.asarray(emg_onset_sampl, dtype=float)) + 1  # MATLAB sample numbers
    if onset.size != len(emg_data):  # one onset per trial (a scalar for one trial)
        raise ValueError("wrong format for EMG onset samples vector: one onset per trial is needed")
    # Trials without an onset (NaN from emg_onset) are skipped
    no_onset = np.flatnonzero(np.isnan(onset))
    for i in no_onset:
        warnings.warn(f"Trial {i + 1} has no movement onset (NaN): skipped.", stacklevel=2)
    if no_onset.size == onset.size:
        raise ValueError("***no trial has a movement onset (all onsets are NaN)***")
    # ECG estimate: 1-30 Hz zero-phase elliptic band-pass (the main ECG band; 2nd-order prototype,
    # 4th-order band-pass), smoothed by two cascaded moving averages
    b, a = ellip(2, 0.1, 50, [1 / (fs / 2), 30 / (fs / 2)], btype="bandpass")
    trials = [np.asarray(e, dtype=float).ravel() for e in emg_data]
    ecg_bl = [np.ravel(baseline_sliding_window_twice(filtfilt(b, a, e), L_ecg[0], L_ecg[1], "mn")[0])
              for e in trials]
    # ECG removal: subtract the ECG estimate from each trial
    pure = [e - c for e, c in zip(trials, ecg_bl)]
    # Synchronization: each trial keeps the trigger_time samples up to its onset and post after it,
    # so all onsets fall on sample trigger_time (MATLAB numbering)
    trigger_time = onset[~np.isnan(onset)].min()
    post = int(mround(duration * fs))  # MATLAB round (fs need not be an integer)
    # A trial must reach onset + post samples (a slice would shorten it silently)
    for i, (p, o) in enumerate(zip(pure, onset)):
        if not np.isnan(o) and int(o) + post > p.size:
            raise ValueError(f"EMG trial {i + 1} has {p.size} samples: {int(o) + post} are needed "
                             f"({post} samples after its onset at sample {int(o) - 1}, 0-based).")
    synch = np.vstack([p[int(o - trigger_time):int(o) + post] for p, o in zip(pure, onset)
                       if not np.isnan(o)])  # the trials with an onset
    # Quantified EMG: envelope (two cascaded moving averages) of the trial average of the full-wave
    # rectified EMG
    emg_avg3 = np.mean(np.abs(synch), axis=0)
    time_vec = np.arange(1, synch.shape[1] + 1) / fs
    emg_quant = np.ravel(baseline_sliding_window_twice(emg_avg3, L_env[0], L_env[1], "mn")[0])
    return emg_quant, synch, ecg_bl, time_vec


def _window_samples(w, fs, name):
    """Convert one or two window lengths in seconds (a scalar is used for both stages) to two
    lengths of round(w * fs) samples (MATLAB rounding), after checking that they are positive,
    finite and at least one sample long."""
    w = np.ravel(np.asarray(w, dtype=float))
    if w.size not in (1, 2) or not np.all(np.isfinite(w)) or not np.all(w > 0):
        raise ValueError(f"{name} must be one or two positive finite lengths (seconds)")
    if np.any(w * fs < 1):
        raise ValueError(f"{name} is shorter than one sample at fs = {fs:g} Hz")
    return [int(v) for v in mround(w * fs) * np.ones(2)]
