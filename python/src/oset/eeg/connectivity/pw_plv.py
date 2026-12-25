"""
pw_plv - Pairwise phase locking value (PLV) of EEG channels in 1-s steps around the movement
onset.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862), where it was named PWPLV. Migrated into OSET in
    2026 with these changes: snake_case name (PWPLV remains as a deprecated MATLAB wrapper); no
    parallel pool (the random draws of phase_est are reproducible); onset and steps rounded to
    samples; more than 9 steps can be plotted; Python port. Details under Revision History.

Also holds the helpers shared with pw_coherence and tc_plv: the input checks, the 1-s step
windows and the contour plots.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox, PWPLV)
    2026: Python implementation
    2026: The onset and the steps are rounded to samples as in MATLAB (were truncated or rounded
        half to even); error when the duration of interest starts before the first sample or
        ends beyond the trial (the windows wrapped around or were shortened silently)
    2026: More than 9 steps are plotted in a near-square grid (plt.subplot failed beyond 9)

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

References:
    [1] J. P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela, "Measuring phase synchrony
        in brain signals," Human Brain Mapping, vol. 8, no. 4, pp. 194-208, 1999,
        doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C.
    [2] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and
        functional connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    [3] R. Sameni and E. Seraj, "A robust statistical framework for instantaneous
        electroencephalogram phase and frequency estimation and analysis," Physiological
        Measurement, vol. 38, no. 12, pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import mround
from oset.eeg.connectivity.plv_phase_seq import plv_phase_seq
from oset.eeg.phase.phase_est import phase_est


def _check_flag(fs, onset_time, freq_rng, duration, plot_flag, eeg):
    """Defaults and checks of the inputs shared by pw_plv and pw_coherence: freq_rng [12, 32] Hz,
    duration [-3, 2] s and plot_flag 'plot' when None; scalar fs and onset_time, two-element
    freq_rng and duration, a list or tuple of trials. Returns (freq_rng, duration, plot_flag)."""
    freq_rng = np.array([12.0, 32.0]) if freq_rng is None else np.asarray(freq_rng, dtype=float)
    duration = np.array([-3.0, 2.0]) if duration is None else np.asarray(duration, dtype=float)
    plot_flag = "plot" if plot_flag is None else plot_flag
    if not (np.isscalar(fs) and np.isscalar(onset_time)):
        raise ValueError("fs and trigger time have to be scalars")
    if freq_rng.size < 2 or duration.size < 2:
        raise ValueError("frequency range and duration of interest have to be vectors [a, b]")
    if not isinstance(eeg, (list, tuple)):
        raise TypeError("input EEG signal has to be a list with one array per trial")
    if plot_flag not in ("plot", "noplot"):
        raise ValueError("typo in your specified plot_flag string")
    return freq_rng, duration, plot_flag


def _steps(onset_time, fs, duration):
    """1-s step boundaries (samples relative to the onset) and their 0-based sample windows
    [lo, hi) around the onset, the MATLAB windows onset_sampl + steps(k) : onset_sampl +
    steps(k + 1) (1-based, both ends included). The onset and the boundaries are rounded half away
    from zero, as in MATLAB. ValueError when the first window starts before the first sample."""
    steps = mround(np.arange(duration[0], duration[1] + 1) * fs)  # MATLAB round (fs need not be an integer)
    onset = mround(onset_time * fs)
    windows = [(int(onset + steps[k]) - 1, int(onset + steps[k + 1]))
               for k in range(len(steps) - 1)]
    if windows and windows[0][0] < 0:  # an index error in MATLAB; a negative start would wrap around
        raise ValueError("the duration of interest starts before the first sample "
                         "(onset_time + duration[0] must be at least one sample)")
    return steps, windows


def _check_windows(windows, n):
    """ValueError when the last window ends beyond the n samples of a trial (an index error in
    MATLAB; the slice would be shortened silently)."""
    if windows and windows[-1][1] > n:
        raise ValueError("the duration of interest ends beyond the end of the trial "
                         f"(sample {windows[-1][1]} of {n})")


def _plot_maps(maps, steps, fs, ylabel):
    """Contour map (8 levels) of each step's channels x channels matrix in one figure, labelled
    with the step's time range around the onset: up to 9 steps in at most a 3 x 3 grid, more
    steps in a near-square grid (ceil(L / ceil(sqrt(L))) x ceil(sqrt(L)))."""
    import matplotlib.pyplot as plt

    L = len(maps)
    grids = {1: (1, 1), 2: (1, 2), 3: (1, 3), 4: (2, 2), 5: (2, 3), 6: (2, 3)}
    if L in grids:
        rows, cols = grids[L]
    else:
        cols = max(int(np.ceil(np.sqrt(L))), 1)  # more than 6 steps: a near-square grid (3 x 3 to 9)
        rows = max(int(np.ceil(L / cols)), 1)
    plt.figure()
    for i, m in enumerate(maps):
        plt.subplot(rows, cols, i + 1)
        plt.contourf(m, 8, cmap="jet")
        plt.xlabel(f"({steps[i] / fs:g}) to ({steps[i + 1] / fs:g}) Sec")
        plt.ylabel(ylabel)


def pw_plv(eeg, fs, onset_time, freq_rng=None, duration=None, pertnum=None, plot_flag=None):
    """Pairwise phase locking value (PLV) of EEG channels in 1-s steps around the movement onset.

    Functional connectivity of the motor cortex in a frequency band, as the phase synchrony of
    every electrode pair [1, 2]. For each trial, the instantaneous phase of every channel in
    freq_rng is estimated by the transfer function perturbation method (phase_est: a Monte Carlo
    average over pertnum randomly perturbed band-pass filters, robust to the phase jumps of
    low-envelope segments [3]). The duration of interest around the onset is cut into
    consecutive 1-s steps; in each step, the PLV of every channel pair (plv_phase_seq: the
    modulus of the mean phasor of the phase difference) is computed, then averaged over the
    trials. The result shows how the phase coupling of the electrodes evolves before and after
    the movement.

    Parameters
    ----------
    eeg : list of array_like
        The trials, each a channels x samples array of the EEG channels of interest (the same
        channels in every trial; any amplitude unit: the result does not depend on it).
    fs : float
        Sampling frequency (Hz); need not be an integer.
    onset_time : float
        Movement onset (s from the start of each trial), the same for all trials (e.g. trials
        already synchronized).
    freq_rng : array_like, optional
        Frequency band of interest [low, high] (Hz); the phase is estimated with center
        (low + high)/2 and bandwidth high - low. Default [12, 32] (beta).
    duration : array_like, optional
        Time range around the onset [-a, b] (s): the steps are the 1-s intervals of
        round((-a, ..., b) * fs) samples from the onset. Default [-3, 2] (five steps).
    pertnum : int, optional
        Number of perturbations of phase_est. Default 100.
    plot_flag : {'plot', 'noplot'}, optional
        Contour maps of the PLV matrices ('plot', default) or none (a warning reminds that the
        plots are off).

    Returns
    -------
    pwplv : list of ndarray
        Channels x channels PLV matrix (dimensionless, 0 to 1) of each step, averaged over the trials; item k is the
        step from duration[0] + k to duration[0] + k + 1 seconds after the onset.

    Raises
    ------
    ValueError
        For invalid inputs, or steps that start before the first sample or end beyond a trial.

    Notes
    -----
    - Sample indexes: the onset is MATLAB sample round(onset_time * fs) (1-based) and each step
      covers the samples from onset + round(t0 * fs) to onset + round(t1 * fs) (1-based, both
      included; consecutive steps share their boundary sample), as in MATLAB.
    - Each PLV is estimated from about fs + 1 samples; for independent phases it is biased
      upwards by about sqrt(pi / (4 fs)), and much more for narrowband phases (the phase
      changes slowly, so the samples are not independent).
    - The phase is estimated over the whole trial; keep the steps away from the trial ends,
      where the band-pass filter transients distort it.
    - Uses the random numbers of phase_est (oset._compat.rand/randn), channel by channel, in
      the MATLAB order.

    Examples
    --------
    Beta-band connectivity of 3 channels over 10 trials of 6 s at 256 Hz, movement onset at
    3.5 s, steps from -3 to +2 s:

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> eeg = [rng.standard_normal((3, 6 * 256)) for _ in range(10)]
    >>> pwplv = pw_plv(eeg, 256, 3.5, [12, 32], [-3, 2], 20, "noplot")  # doctest: +SKIP
    """
    freq_rng, duration, plot_flag = _check_flag(fs, onset_time, freq_rng, duration, plot_flag, eeg)
    pertnum = 100 if pertnum is None else pertnum
    # band of the phase estimation and 1-s steps (sample windows around the onset)
    f0 = (freq_rng[1] + freq_rng[0]) / 2
    bw = freq_rng[1] - freq_rng[0]
    steps, windows = _steps(onset_time, fs, duration)
    plv_gen = []
    for x in eeg:
        x = np.atleast_2d(np.asarray(x, dtype=float))
        _check_windows(windows, x.shape[1])
        m = x.shape[0]
        # instantaneous phase of every channel by the TFP method, over the whole trial
        phase = np.vstack([phase_est(x[i], fs, f0, bw, pertnum)[0] for i in range(m)])
        # PLV of every channel pair in every step (boundary samples included)
        plv_all = []
        for lo, hi in windows:
            P = np.zeros((m, m))
            for j in range(m):
                for c in range(m):
                    P[j, c] = plv_phase_seq(phase[j, lo:hi], phase[c, lo:hi])
            plv_all.append(P)
        plv_gen.append(plv_all)
    # average over the trials
    pwplv = [sum(p[i] for p in plv_gen) / len(eeg) for i in range(len(windows))]
    if plot_flag == "plot":
        _plot_maps(pwplv, steps, fs, f"Pairwise PLV ({freq_rng[0]:g}-{freq_rng[1]:g}Hz)")
    else:
        warnings.warn("Result visualization is OFF, change the setting if you wish to visualize "
                      "the connectivity results!!")
    return pwplv
