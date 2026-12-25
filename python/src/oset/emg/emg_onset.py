"""
emg_onset - EMG (movement) onset detection by thresholding the trend of the windowed standard
deviation.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    calls baseline_sliding_window_twice (it had a local copy of BaseLine2); NaN outputs and a
    warning when no onset is found (the empty outputs made emg_trials_from_bdf fail); several
    channels raise an error (they were mixed into one sequence); Python port. Details under
    Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python implementation
    2026: NaN outputs and a warning when no onset is found (were empty arrays)
    2026: Several channels raise ValueError; they were raveled into one sequence
    2026-12-24: A constant (zero-variance) trial returns the no-onset result (NaN, with a
        warning); the zero threshold was reached by the zero STD trend at the first window

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset.generic.filters.baseline_sliding_window_twice import baseline_sliding_window_twice


def emg_onset(emg, fs, W, Trl=None, th_coeff=None):
    """EMG (movement) onset detection by thresholding the trend of the windowed standard deviation.

    Detects the movement onset of one EMG trial (e.g. a surface EMG of an active muscle during a
    cued or self-paced motor task) with a simple two-stage thresholding scheme, a variant of the
    double-threshold framework of Bonato et al. (1998) and Drapala et al. (2012):

    1. Event detection: the standard deviation (STD) of the EMG is computed in consecutive
       windows of W + 1 samples, with a step of W samples (adjacent windows share one sample).
       The STD follows the local EMG amplitude, which rises sharply when the muscle activates.
    2. Trend: the STD sequence is smoothed by two cascaded centered moving averages of 51
       windows each (baseline_sliding_window_twice with L1 = L2 = 50, 'mn'), which suppresses
       isolated spikes, e.g. QRS complexes of the ECG picked up by the EMG electrodes.
    3. Onset: the first window whose smoothed STD reaches th_coeff times the STD of the whole
       trial. The onset sample is W times the (1-based) index of that window, the last-but-one
       sample of the window, returned 0-based.

    The threshold is relative to the whole trial, which contains both rest and activity;
    th_coeff (and W) are empirical and should be tuned to the recording and the task. The trend
    spans about 100 windows (two cascaded 51-window averages), so the detected onset may precede
    or follow the true onset, depending on th_coeff relative to the rest and active STD levels.
    The function also prints the detected onset.

    Parameters
    ----------
    emg : array_like
        EMG of one trial, one channel (1-D, 1 x N or N x 1; any amplitude unit: the threshold is
        relative to its STD), preferably with its baseline drift
        removed (see emg_trials_from_bdf). A matrix (several channels) raises ValueError: call
        emg_onset once per channel. The trial must be longer than W samples.
    fs : float
        Sampling frequency (Hz); need not be an integer.
    W : int
        Window step of the STD (samples, positive integer); each window has W + 1 samples
        (e.g. 30 samples, 15 ms, at 2048 Hz).
    Trl : int, optional
        Trial number, only used in the printed and warning messages (default 1).
    th_coeff : float, optional
        Threshold coefficient, a multiple of the STD of the whole trial (default 1).

    Returns
    -------
    onset_sampl : int or float
        Onset sample (0-based; the MATLAB value minus 1); NaN, with a warning, if the smoothed STD
        never reaches the threshold or the trial is constant (zero variance: no transition, e.g.
        an all-zero or a flat nonzero record).
    onset_time : float
        Onset time in seconds (the MATLAB sample number divided by fs, the same value as in
        MATLAB); NaN if no onset.

    References
    ----------
    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

    P. Bonato, T. D'Alessio, and M. Knaflitz, "A statistical method for the measurement of muscle
    activation intervals from surface myoelectric signal during gait," IEEE Transactions on
    Biomedical Engineering, vol. 45, no. 3, pp. 287-299, 1998, doi:10.1109/10.661154.

    J. Drapala, K. Brzostowski, A. Szpala, and A. Rutkowska-Kucharska, "Two stage EMG onset
    detection method," Archives of Control Sciences, vol. 22, no. 4, pp. 427-440, 2012,
    doi:10.2478/v10170-011-0033-z.

    Examples
    --------
    Simulated 6 s trial at 2048 Hz: rest noise, then muscle activity from 3.5 s.

    >>> import numpy as np
    >>> fs = 2048; t = np.arange(6 * fs) / fs
    >>> rng = np.random.default_rng(0)
    >>> emg = 0.05 * rng.standard_normal(t.size) + (t >= 3.5) * rng.standard_normal(t.size)
    >>> onset_sampl, onset_time = emg_onset(emg, fs, 30)  # doctest: +SKIP
    """
    # Defaults of the optional arguments
    Trl = 1 if Trl is None else Trl
    th_coeff = 1 if th_coeff is None else th_coeff
    if np.isscalar(emg) or np.size(emg) == 1:
        raise ValueError("input EMG has to be a double vector or matrix")
    # One channel only: a matrix would be raveled into one sequence
    if sum(d > 1 for d in np.shape(emg)) > 1:
        raise ValueError("***input EMG has to be one channel (a vector); call emg_onset once per channel***")
    if not (np.isscalar(fs) and np.isscalar(W)):
        raise ValueError("sampling frequency and window length have to scalars")
    x = np.asarray(emg, dtype=float).ravel()
    W = int(W)
    # A constant trial (zero variance) has no transition: no onset (its zero STD trend would
    # reach the zero threshold at once)
    if x.size and np.all(x == x[0]):
        warnings.warn(f"No movement onset found for trial {Trl}: the EMG is constant (zero variance).",
                      stacklevel=2)
        return np.nan, np.nan
    # Event detection: STD of consecutive windows of W + 1 samples, step W
    emg_std = np.array([np.std(x[s:s + W + 1], ddof=1) for s in range(0, len(x) - W, W)])
    # Trend of the STD: two cascaded 51-window moving averages damp isolated peaks (e.g. ECG QRS
    # complexes) and keep the sustained rise of muscle activity
    trend = np.ravel(baseline_sliding_window_twice(emg_std, 50, 50, "mn")[0])
    # Onset: first window whose STD trend reaches th_coeff times the STD of the whole trial (rest
    # and activity together)
    th = th_coeff * np.std(x, ddof=1)
    hit = np.flatnonzero(trend >= th)
    if hit.size == 0:
        warnings.warn(f"No movement onset found for trial {Trl}: the smoothed EMG standard deviation "
                      f"never reaches {th_coeff:g} times that of the whole EMG.", stacklevel=2)
        return np.nan, np.nan
    print("*" * 103)
    onset = W * (hit[0] + 1)  # MATLAB sample number (1-based): last-but-one sample of the window
    onset_time = onset / fs
    print(f"**  Detected Movement Onset for Trial {Trl} is on sample ({onset}), corresponding "
          f"to time ({onset_time:.2f}) seconds  **")
    print("*" * 103)
    return onset - 1, onset_time
