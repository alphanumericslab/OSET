"""
trigger_synch - Synchronizes EEG (and EMG) trials on their movement onsets.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    onset_time may be a vector (one onset per trial); each row of ensemble_eeg is its own trial
    (all rows were the last trial); synch_emg holds all the trials; onsets and duration rounded
    to samples; a trial with a NaN onset is skipped; time_vec common to all trials; Python port.
    Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python implementation
    2026: A trial with a NaN onset (from emg_onset) is skipped with a warning; an error if none
        remains (was an int(nan) error)
    2026: time_vec is (1:trigger_time+post)/fs, common to all trials, with the onsets at
        trigger_time_sec (was the sample numbers of the last trial / fs: it depended on the trial
        order and was offset from trigger_time_sec)
    2026 (v5.1.0): A trial that ends before its onset + duration raises ValueError naming the
        trial (the trial was cut short without a message, so the ensemble had fewer samples than
        time_vec, or np.vstack failed), as the MATLAB error trigger_synch:shortTrial

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

References:
    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import mround


def _synch(trials, onset, trigger, post, kind):
    """Cut every trial with an onset (a NaN onset, from emg_onset, is skipped): the 0-based
    samples onset - trigger to onset + post - 1, i.e. the MATLAB samples onset - trigger + 1 to
    onset + post, so that every onset falls on the same sample. A trial that ends before
    onset + post raises ValueError (a slice would shorten it silently)."""
    out = []
    for i, (x, o) in enumerate(zip(trials, onset)):
        if np.isnan(o):
            continue
        x = np.ravel(np.asarray(x, dtype=float), order="F")
        if int(o) + post > x.size:
            raise ValueError(f"{kind} trial {i + 1} has {x.size} samples: {int(o) + post} are needed "
                             f"({post} samples after its onset at sample {int(o)}).")
        out.append(x[int(o - trigger):int(o) + post])
    return out


def trigger_synch(eeg, fs, onset_time, duration=None, emg=None):
    """Synchronize EEG (and EMG) trials on their movement onsets.

    Event-related analyses average repeated trials aligned on the event. With onsets at
    different times in the trials, each trial is cut so that its onset falls on the same sample:
    with m the earliest onset (MATLAB sample number), every trial keeps the m samples up to and
    including its onset and round(duration * fs) samples after it. The aligned trials share one
    time axis, on which every onset is at m / fs (trigger_time_sec). The EMG trials, when given,
    are cut identically. Typical use: the input stage of trigger_avg_erp and trigger_avg_tf_erp.

    Parameters
    ----------
    eeg : list of array_like
        The trials, each a vector of the EEG channel of interest (any amplitude unit; e.g. from
        emg_trials_from_bdf, ADC units).
    fs : float
        Sampling frequency (Hz); need not be an integer.
    onset_time : array_like
        Onset times (s from the start of each trial), one per trial; the onset of trial i is
        MATLAB sample round(onset_time[i] * fs) (1-based, rounded half away from zero). A trial
        with a NaN onset (no onset found by emg_onset) is skipped with a warning naming it
        (trial numbers from 1, as in MATLAB); if no trial has an onset, ValueError is raised.
    duration : float, optional
        Duration kept after the onset (s); round(duration * fs) samples. Default 2.
    emg : list of array_like, optional
        Trials of the EMG channel of interest, cut like eeg (any amplitude unit). Default none.

    Returns
    -------
    ensemble_eeg : ndarray
        Synchronized EEG trials, trials x (m + round(duration * fs)) (units of eeg).
    synch_eeg : list of ndarray
        Synchronized EEG trials (units of eeg; the trials with an onset, in their order; also for
        ensemble_eeg and synch_emg).
    trigger_time_sec : float
        Onset time on the synchronized axis (s), m / fs, with m the earliest onset (samples).
    time_vec : ndarray
        Time vector (s) common to all trials, (1, ..., m + post) / fs with
        post = round(duration * fs); sample m (1-based) of every synchronized trial is that
        trial's onset, so the onsets sit at time_vec[m - 1] = trigger_time_sec.
    synch_emg : list of ndarray
        Synchronized EMG trials (units of emg; only returned when emg is given).

    Raises
    ------
    TypeError
        If eeg or emg is not a list or tuple.
    ValueError
        For non-scalar fs or duration, when no trial has an onset, or when an EEG or EMG trial
        with an onset has fewer than round(onset_time * fs) + round(duration * fs) samples (the
        message names the trial, numbered from 1, its length and the samples needed).

    Notes
    -----
    Every trial must contain round(duration * fs) samples after its onset; a shorter trial is an
    error (it is not cut short or padded).

    Examples
    --------
    Three trials at 500 Hz with onsets at 1, 1.2 and 1.1 s, 2 s kept after each:

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> eeg = [rng.standard_normal(2000) for _ in range(3)]
    >>> ens, _, t_on, t = trigger_synch(eeg, 500, [1, 1.2, 1.1], 2)
    >>> ens.shape, float(t_on)
    ((3, 1500), 1.0)
    """
    duration = 2 if duration is None else duration
    emg = [] if emg is None else emg
    if not (isinstance(eeg, (list, tuple)) and isinstance(emg, (list, tuple))):
        raise TypeError("input EEG/EMG data have to be lists with one array per trial")
    if not (np.isscalar(fs) and np.isscalar(duration)):
        raise ValueError("specified sampling frequency and duration have to be scalars")
    # onset samples; the trials without an onset (NaN from emg_onset) are skipped
    onset = mround(np.atleast_1d(np.asarray(onset_time, dtype=float)) * fs)  # MATLAB round
    no_onset = np.flatnonzero(np.isnan(onset))
    for i in no_onset:
        warnings.warn(f"Trial {i + 1} has no movement onset (NaN): skipped.", stacklevel=2)
    keep = [i for i in range(len(eeg)) if i not in set(no_onset)]
    if not keep:
        raise ValueError("***no trial has a movement onset (all onsets are NaN)***")
    # every trial keeps the trigger samples up to its onset and post samples after it, so that
    # every onset falls on sample trigger (the earliest onset)
    trigger = onset[~np.isnan(onset)].min()
    post = int(mround(duration * fs))
    synch_eeg = _synch(eeg, onset, trigger, post, "EEG")
    # onsets at time_vec[trigger - 1] = trigger_time_sec (MATLAB time_vec(trigger_time))
    time_vec = np.arange(1, trigger + post + 1) / fs
    ensemble = np.vstack(synch_eeg)
    out = (ensemble, synch_eeg, trigger / fs, time_vec)
    if emg:
        out += (_synch(emg, onset, trigger, post, "EMG"),)
    return out
