"""
pw_coherence - Pairwise magnitude squared coherence (MSC) of EEG channels in 1-s steps around the
movement onset.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862), where it was named PWCoherence. Migrated into
    OSET in 2026 with these changes: snake_case name (PWCoherence remains as a deprecated MATLAB
    wrapper); calls bp_filter_complex_ma (it had a local copy of BPFilter5); onset and steps
    rounded to samples; Welch segments set by the inputs seg_len and overlap (the fixed
    1024-sample window failed below 1024 Hz); the MSC is averaged over the bins inside freq_rng
    (it was over all the bins); more than 9 steps can be plotted; Python port. Details under
    Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox, PWCoherence)
    2026: Python implementation
    2026: The onset and the steps are rounded to samples as in MATLAB; error when the duration of
        interest starts before the first sample or ends beyond the trial (the windows wrapped
        around or were shortened silently)
    2026: Welch segments set by the new inputs seg_len (default 0.2 s) and overlap (default
        0.5): about 8-9 segments per 1-s step (were 1024 samples, then two 0.5-s segments with a
        1-sample overlap: a bias of about 0.5 for independent channels). The MSC is averaged over
        the bins inside freq_rng (was over all the bins)
    2026: More than 9 steps are plotted in a near-square grid (plt.subplot failed beyond 9)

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

from oset._compat import mround, mscohere
from oset.eeg.connectivity.pw_plv import _check_flag, _check_windows, _plot_maps, _steps
from oset.generic.filters.bp_filter_complex_ma import bp_filter_complex_ma


def pw_coherence(eeg, fs, onset_time, freq_rng=None, duration=None, plot_flag=None, seg_len=None,
                 overlap=None):
    """Pairwise magnitude squared coherence (MSC) of EEG channels in 1-s steps around the onset.

    Functional connectivity of the motor cortex in a frequency band, as the spectral coherence of
    every electrode pair. The magnitude squared coherence of two signals x and y::

        C_xy(f) = |S_xy(f)|^2 / (S_xx(f) S_yy(f))

    is between 0 (no linear relation at frequency f) and 1 (a constant gain and phase relation).
    Each trial is band-pass filtered in freq_rng (bp_filter_complex_ma, order 5); the duration of
    interest around the onset is cut into consecutive 1-s steps, and in each step the MSC of
    every channel pair is estimated by Welch's method (mscohere: Hamming segments of seg_len
    seconds with the given overlap), averaged over the frequency bins inside freq_rng, then over
    the trials. Unlike the PLV (pw_plv), the coherence weights the phase relation by the
    amplitudes.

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
        Frequency band of interest [low, high] (Hz). Default [12, 32] (beta).
    duration : array_like, optional
        Time range around the onset [-a, b] (s): the steps are the 1-s intervals of
        round((-a, ..., b) * fs) samples from the onset. Default [-3, 2] (five steps).
    plot_flag : {'plot', 'noplot'}, optional
        Contour maps of the MSC matrices ('plot', default) or none (a warning reminds that the
        plots are off).
    seg_len : float, optional
        Length of the Welch segments (Hamming windows), in seconds: round(seg_len * fs)
        samples, at least 2 samples and at most 1 s (one step). Default 0.2 s, which gives
        K = 8 or 9 segments per 1-s step with overlap = 0.5 (see the bias in the Notes) and a
        2.5-Hz bin spacing (5-Hz resolution), fine enough for bands of a few Hz.
    overlap : float, optional
        Overlap of consecutive Welch segments, as a fraction of seg_len in [0, 1)
        (round(overlap * round(seg_len * fs)) samples). Default 0.5, the usual Welch overlap for
        a Hamming window (nearly twice as many segments as without overlap, almost independent
        for white signals).

    Returns
    -------
    pwcoher : list of ndarray
        Channels x channels MSC matrix (magnitude-squared coherence, dimensionless, 0 to 1) of each step, averaged over the trials; item k is the step
        from duration[0] + k to duration[0] + k + 1 seconds after the onset.

    Raises
    ------
    ValueError
        If seg_len or overlap is invalid, if no frequency bin falls inside freq_rng (decrease
        seg_len or widen the band), or if the steps start before the first sample or end beyond
        a trial.

    Notes
    -----
    - Sample indexes: the onset is MATLAB sample round(onset_time * fs) (1-based) and each step
      covers the samples from onset + round(t0 * fs) to onset + round(t1 * fs) (1-based, both
      included: N = about fs + 1 samples; consecutive steps share their boundary sample), as in
      MATLAB.
    - mscohere uses a DFT of 2 * round(seg_len * fs) points and two-sided bins (0 to fs); the
      MSC is averaged over the bins f with freq_rng[0] <= f <= freq_rng[1].
    - The MSC of K Welch segments is biased upwards: for independent channels its expected value
      is about 1/K_eff, where K_eff <= K is the number of effectively independent segments, so
      values near 1/K_eff mean no coherence. With noverlap = round(overlap * L) samples of a
      segment of L samples, a step of N samples has K = floor((N - noverlap) / (L - noverlap))
      segments; K_eff = K for independent white channels (MSC about 0.11 with the defaults,
      K = 9 at 512 Hz). The band-pass prefilter makes the channels narrowband and correlated over
      a few tenths of a second, so the overlapping segments are less independent: about 0.2 for
      independent white EEG in the default band [12, 32] Hz at 512 Hz.

    References
    ----------
    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

    Examples
    --------
    Beta-band coherence of 3 channels over 10 trials of 6 s at 256 Hz, movement onset at 3.5 s,
    steps from -3 to +2 s:

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> eeg = [rng.standard_normal((3, 6 * 256)) for _ in range(10)]
    >>> pwcoher = pw_coherence(eeg, 256, 3.5, [12, 32], [-3, 2], "noplot")  # doctest: +SKIP
    """
    freq_rng, duration, plot_flag = _check_flag(fs, onset_time, freq_rng, duration, plot_flag, eeg)
    # band-pass prefilter and 1-s steps (sample windows around the onset)
    f0 = (freq_rng[1] + freq_rng[0]) / 2
    bw = freq_rng[1] - freq_rng[0]
    steps, windows = _steps(onset_time, fs, duration)
    # Welch segments and the bins inside the band
    seg_len = 0.2 if seg_len is None else seg_len  # Welch segment (s): 8-9 segments per 1-s step
    overlap = 0.5 if overlap is None else overlap  # Welch overlap (fraction of seg_len)
    if not (np.isscalar(seg_len) and np.isfinite(seg_len) and mround(seg_len * fs) >= 2
            and seg_len <= 1):
        raise ValueError("seg_len must be a scalar in seconds, of at least 2 samples and at most "
                         "1 s (one step)")
    if not (np.isscalar(overlap) and 0 <= overlap < 1):
        raise ValueError("overlap must be a scalar fraction in [0, 1)")
    wlen = int(mround(seg_len * fs))  # Welch segment (samples)
    noverlap = int(mround(overlap * wlen))  # overlapping samples
    f_bins = np.arange(2 * wlen) * fs / (2 * wlen)  # two-sided bin frequencies of mscohere
    in_band = (f_bins >= freq_rng[0]) & (f_bins <= freq_rng[1])
    if not in_band.any():
        raise ValueError(f"no frequency bin (spacing {fs / (2 * wlen):g} Hz) inside freq_rng: "
                         "decrease seg_len or widen the band")
    coher = []
    for x in eeg:
        bp = np.atleast_2d(bp_filter_complex_ma(np.atleast_2d(np.asarray(x, dtype=float)),
                                                f0 / fs, bw / fs, 5))
        m = bp.shape[0]
        _check_windows(windows, bp.shape[1])
        # Welch MSC of every channel pair in every step (boundary samples included)
        msc = []
        for lo, hi in windows:
            C = np.zeros((m, m))
            for j in range(m):
                for c in range(m):
                    cxy = mscohere(bp[j, lo:hi], bp[c, lo:hi], wlen, noverlap, 2 * wlen, fs,
                                   "twosided")[0]
                    C[j, c] = np.mean(cxy[in_band])  # over the bins inside freq_rng
            msc.append(C)
        coher.append(msc)
    # average over the trials
    pwcoher = [sum(c[i] for c in coher) / len(eeg) for i in range(len(windows))]
    if plot_flag == "plot":
        _plot_maps(pwcoher, steps, fs, f"Pairwise MSC ({freq_rng[0]:g}-{freq_rng[1]:g}Hz)")
    else:
        warnings.warn("Result visualization is OFF, change the setting if you wish to visualize "
                      "the connectivity results!!")
    return pwcoher
