"""
emg_trials_from_bdf - Reads EEG/EMG trials from BioSemi BDF files, removes the baseline drift and
detects the EMG (movement) onsets.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862), where it was named bdf2mat_main. Migrated into
    OSET in 2026 with these changes: renamed from bdf2mat_main (it remains as a deprecated
    MATLAB wrapper); the call to emg_onset fixed (every call with onset_flag = 1 failed); the
    windows scaled by fs/2048 (tuned for 2048 Hz); a trial without an onset gets NaN; the onset
    is detected once with 'nodrift', on the first channel of a vector emg_ch; Python port.
    Details under Revision History.

Revision History:
    2018: First release as bdf2mat_main (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python implementation
    2026: Renamed from bdf2mat_main (purpose-based names; the MATLAB name bdf2mat_main remains as a
        deprecated wrapper)
    2026: Windows scaled by fs/2048 (tuned for 2048 Hz BioSemi recordings; identical results at
        2048 Hz); a trial without an onset gets NaN (with a warning)
    2026: With drift_flag = 'nodrift' the onset is detected once (it was detected twice with the
        same result, the first time reported as trial 1)
    2026: With a vector emg_ch the onset is detected on the first channel, emg_ch[0] (the channels
        were raveled into one sequence; emg_onset now rejects several channels)

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.emg.emg_onset import emg_onset
from oset.generic.filters.baseline_sliding_window_twice import baseline_sliding_window_twice
from oset.io.eeg_read_bdf import eeg_read_bdf


def emg_trials_from_bdf(trl_num, elec_num, emg_ch, eeg_ch, filename, drift_flag=None, onset_flag=None):
    """Read EEG/EMG trials from BioSemi BDF files, remove the drift and detect the EMG onsets.

    Reads one BioSemi BDF file per trial of a motor-task session (EEG and EMG recorded together)
    and conditions the trials for ERP and EMG analysis:

    1. Reading: eeg_read_bdf reads all channels; the EEG channels of interest are taken among the
       first elec_num channels (the EEG electrodes) and the EMG channel(s) among all channels of
       the file.
    2. Drift removal: the baseline drift is estimated by two cascaded centered moving averages of
       round(700 * fs / 2048) and round(500 * fs / 2048) samples (0.34 and 0.24 s;
       baseline_sliding_window_twice, 'mn') and subtracted, from the EMG and, with
       drift_flag = 'drift', from the EEG.
    3. Onset detection (onset_flag = 1): emg_onset on the drift-free EMG channel of interest,
       with a standard-deviation window step of round(30 * fs / 2048) samples (15 ms, at least
       2), the default threshold coefficient (1) and the trial number in its messages.

    The window lengths were tuned for 2048 Hz BioSemi recordings and are scaled to the sampling
    frequency of each file (MATLAB rounding).

    Parameters
    ----------
    trl_num : int
        Number of trials (files 1..trl_num).
    elec_num : int
        Number of EEG electrodes, the first elec_num channels of the files.
    emg_ch : int or array_like
        EMG channel of interest (0-based, among all channels of the file). A vector of channels is
        accepted: emg_data then holds all of them (channels x samples) and the movement onset is
        detected on the first one, emg_ch[0] (emg_onset takes one channel).
    eeg_ch : int or array_like
        EEG channel(s) of interest (0-based, among the EEG electrodes).
    filename : str
        File name format with one integer field for the trial number, e.g. 'trial_%d.bdf'
        (trials 1..trl_num, as in MATLAB).
    drift_flag : str, optional
        'drift' (default) removes the drift of the EMG and EEG; 'nodrift' removes it from the
        EMG only.
    onset_flag : int, optional
        1 (default) detects the movement onset of every trial; 0 skips it.

    Returns
    -------
    eeg_data : list of ndarray
        EEG channels of interest of each trial (1-D for a scalar eeg_ch, else channels x
        samples), drift-free with 'drift'; in ADC units (the raw BDF digital values of
        eeg_read_bdf: no gain is applied).
    emg_data : list of ndarray
        Drift-free EMG channel(s) of interest of each trial (1-D for a scalar emg_ch, else
        channels x samples); in ADC units, as eeg_data.
    fs : float
        Sampling frequency (Hz) of the files (that of the last file read).
    emg_onset_sampl : ndarray
        0-based onset sample of each trial, NaN without onset (only returned when
        onset_flag == 1).
    emg_onset_time : ndarray
        Onset time (seconds) of each trial, NaN without onset (only returned when
        onset_flag == 1).

    Notes
    -----
    Each trial must be longer than the onset window (see emg_onset).

    References
    ----------
    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

    Examples
    --------
    10 trials, 64 EEG electrodes, EMG on channel 64 (0-based), EEG channel C3 = 12 (0-based).

    >>> eeg_data, emg_data, fs, onset_sampl, onset_time = emg_trials_from_bdf(
    ...     10, 64, 64, 12, "subject1_trial_%d.bdf")  # doctest: +SKIP
    """
    # Inputs and defaults
    drift_flag = "drift" if drift_flag is None else drift_flag
    onset_flag = 1 if onset_flag is None else onset_flag
    if not (np.isscalar(trl_num) and np.isscalar(elec_num) and np.isscalar(onset_flag)):
        raise ValueError("trial and electrode numbers have to be a scalar")
    if not (isinstance(filename, str) and isinstance(drift_flag, str)):
        raise TypeError("filename and drift_flag have to be strings")
    if drift_flag not in ("drift", "nodrift"):
        raise ValueError("typo in your specified drift_flag string")
    # Read and condition the trials, one file per trial
    emg_data, eeg_data = [], []
    onset_sampl = np.zeros(int(trl_num))
    onset_time = np.zeros(int(trl_num))
    approach = "mn"
    fs = None
    for i in range(int(trl_num)):
        # Read the file and separate the EEG and EMG channels of interest
        data, _, _, _, fs, _, _, _ = eeg_read_bdf(filename % (i + 1), "all", "n")
        # Windows tuned for 2048 Hz BioSemi recordings, scaled to fs
        L = np.maximum(1, mround(np.array([700, 500]) * fs / 2048)).astype(int)  # drift baselines
        window = max(2, mround(30 * fs / 2048))  # onset STD window (15 ms)
        eeg_all = data[:int(elec_num)]
        emg = data[emg_ch] if np.isscalar(emg_ch) else data[np.asarray(emg_ch, dtype=int)]
        eeg = eeg_all[eeg_ch] if np.isscalar(eeg_ch) else eeg_all[np.asarray(eeg_ch, dtype=int)]
        # Drift removal: subtract the two-stage moving-average baseline (always from the EMG, for
        # onset detection; from the EEG only with "drift"). The EEG keeps its recording reference.
        emg = emg - baseline_sliding_window_twice(emg, L[0], L[1], approach)[0]
        if drift_flag == "drift":
            eeg = eeg - baseline_sliding_window_twice(eeg, L[0], L[1], approach)[0]
        # EMG onset, on the channel of interest (the first one if emg_ch is a vector)
        if onset_flag == 1:
            onset_sampl[i], onset_time[i] = emg_onset(np.atleast_2d(emg)[0], fs, window, i + 1, None)
        emg_data.append(emg)
        eeg_data.append(eeg)
    if onset_flag == 1:
        return eeg_data, emg_data, fs, onset_sampl, onset_time
    return eeg_data, emg_data, fs
