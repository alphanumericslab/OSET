"""
tc_plv - Time course of the phase locking value (PLV) between EEG channels in 1-s steps around
the movement onset.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862), where it was named TCPLV. Migrated into OSET in
    2026 with these changes: snake_case name (TCPLV remains as a deprecated MATLAB wrapper); no
    parallel pool (the random draws of phase_est are reproducible); a numeric channel pair and a
    single trial handled; onset and steps rounded to samples; refchan input (the reference
    channel was hard-coded as channel 6, still the default); Python port. Details under Revision
    History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox, TCPLV)
    2026: Python implementation
    2026: The onset and the steps are rounded to samples as in MATLAB; error when the duration of
        interest starts before the first sample or ends beyond the trial (the windows wrapped
        around or were shortened silently)
    2026: refchan input: the reference channel of pairofint 'all' (was hard-coded as channel 6,
        0-based 5, still the default)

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

import numpy as np

from oset.eeg.connectivity.plv_phase_seq import plv_phase_seq
from oset.eeg.connectivity.pw_plv import _check_windows, _steps
from oset.eeg.phase.phase_est import phase_est


def tc_plv(eeg, fs, onset_time, freq_rng=None, duration=None, pairofint=None, pertnum=None,
           refchan=None):
    """Time course of the PLV between EEG channels in 1-s steps around the movement onset.

    Follows the phase synchrony of one electrode pair, or of a reference electrode with every
    electrode, before and after a movement [1, 2]. For each trial, the instantaneous phase of the
    channels in freq_rng is estimated by the transfer function perturbation method (phase_est: a
    Monte Carlo average over pertnum randomly perturbed band-pass filters, robust to the phase
    jumps of low-envelope segments [3]). The duration of interest around the onset is cut into
    consecutive 1-s steps; in each step the PLV (plv_phase_seq: the modulus of the mean phasor
    of the phase difference) is computed, then averaged over the trials:

    - pairofint = 'all': the PLV of the reference channel refchan with every channel, a
      channels x steps map (row refchan is 1);
    - pairofint = [a, b]: the PLV time course of channels a and b.

    pw_plv gives the full channels x channels matrix of every step.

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
    pairofint : str or array_like, optional
        'all' (default), or the channel pair of interest [a, b] (0-based channel indexes).
    pertnum : int, optional
        Number of perturbations of phase_est. Default 100.
    refchan : int, optional
        0-based reference channel of pairofint 'all', an integer between 0 and the number of
        channels - 1 (default 5: MATLAB's channel 6, C3 in the montage of the original toolbox,
        which needs at least 6 channels). Not used with a channel pair.

    Returns
    -------
    tcplv : ndarray
        PLV (dimensionless, 0 to 1) averaged over the trials: channels x steps ('all') or steps (a channel pair); column
        (item) k is the step from duration[0] + k to duration[0] + k + 1 seconds after the
        onset.

    Raises
    ------
    ValueError
        For invalid inputs (including refchan), or steps that start before the first sample or
        end beyond a trial.

    Notes
    -----
    - Sample indexes: the onset is MATLAB sample round(onset_time * fs) (1-based) and each step
      covers the samples from onset + round(t0 * fs) to onset + round(t1 * fs) (1-based, both
      included; consecutive steps share their boundary sample), as in MATLAB.
    - Each PLV is estimated from about fs + 1 samples, so it is biased upwards for unrelated
      phases (see pw_plv).
    - Uses the random numbers of phase_est (oset._compat.rand/randn), channel by channel, in
      the MATLAB order.

    Examples
    --------
    Beta-band PLV time course of channels 0 and 1 over 10 trials of 6 s at 256 Hz, movement
    onset at 3.5 s, steps from -3 to +2 s:

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> eeg = [rng.standard_normal((3, 6 * 256)) for _ in range(10)]
    >>> tcplv = tc_plv(eeg, 256, 3.5, [12, 32], [-3, 2], [0, 1], 20)  # doctest: +SKIP
    """
    freq_rng = np.array([12.0, 32.0]) if freq_rng is None else np.asarray(freq_rng, dtype=float)
    duration = np.array([-3.0, 2.0]) if duration is None else np.asarray(duration, dtype=float)
    pairofint = "all" if pairofint is None else pairofint
    pertnum = 100 if pertnum is None else pertnum
    refchan = 5 if refchan is None else refchan  # 0-based (MATLAB 6, C3 in the original montage)
    if isinstance(refchan, (bool, np.bool_)) or not isinstance(refchan, (int, float, np.integer, np.floating)) \
            or refchan != np.round(refchan) or refchan < 0:
        raise ValueError("refchan must be an integer between 0 and the number of channels - 1")
    refchan = int(refchan)
    if not (np.isscalar(fs) and np.isscalar(onset_time) and np.isscalar(pertnum)):
        raise ValueError("fs, trigger time and number of perturbations have to be scalars")
    if freq_rng.size < 2 or duration.size < 2:
        raise ValueError("frequency range and duration of interest have to be vectors [a, b]")
    if not isinstance(eeg, (list, tuple)):
        raise TypeError("input EEG signal has to be a list with one array per trial")
    if not isinstance(pairofint, str) and np.size(pairofint) < 2:
        raise ValueError("wrong format for pariofint variable")
    # band of the phase estimation and 1-s steps (sample windows around the onset)
    f0 = (freq_rng[1] + freq_rng[0]) / 2
    bw = freq_rng[1] - freq_rng[0]
    _, windows = _steps(onset_time, fs, duration)
    gen = []
    for x in eeg:
        x = np.atleast_2d(np.asarray(x, dtype=float))
        _check_windows(windows, x.shape[1])
        if isinstance(pairofint, str) and refchan >= x.shape[0]:
            raise ValueError("refchan must be an integer between 0 and the number of channels - 1 "
                             f"({x.shape[0] - 1})")
        # instantaneous phase of the channels (all, or the pair) by the TFP method, over the trial
        if not isinstance(pairofint, str):
            x = x[[int(pairofint[0]), int(pairofint[1])]]
        phase = np.vstack([phase_est(x[i], fs, f0, bw, pertnum)[0] for i in range(x.shape[0])])
        # PLV of the reference channel with every channel, or of the pair, in every step
        if isinstance(pairofint, str):
            gen.append(np.array([[plv_phase_seq(phase[refchan, lo:hi], phase[j, lo:hi])
                                  for lo, hi in windows] for j in range(phase.shape[0])]))
        else:
            gen.append(np.array([plv_phase_seq(phase[0, lo:hi], phase[1, lo:hi])
                                 for lo, hi in windows]))
    # average over the trials
    if isinstance(pairofint, str):
        return sum(gen) / len(gen)
    return np.mean(np.vstack(gen), axis=0)
