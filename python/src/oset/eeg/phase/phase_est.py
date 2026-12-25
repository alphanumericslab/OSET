"""
phase_est - Instantaneous phase, frequency and envelope of a signal in one band by the transfer
function perturbation (TFP) method.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    calls bp_filter_complex_ma (it had a local copy of BPFilter5); typos that made every call
    with pertnum fail fixed; averages along the perturbations (pertnum = 1 gave scalars); the
    dither SD is relative to the SD of the band-filtered signal (it was an absolute level);
    Python port. Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python port. Accepts a column vector; a matrix or a scalar raises ValueError.
    2026: The dither SD is 1e-4 times the SD of the band-filtered signal (it was the absolute
        level 1e-4, so at a signal scale of 1e-5 the amplitude was about 12 times too large).

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import hilbert

from oset._compat import rand, randn
from oset.generic.filters.bp_filter_complex_ma import bp_filter_complex_ma


def phase_est(sig, fs, f0, bw_base, pertnum=None):
    """Instantaneous phase, frequency and envelope in one band by transfer function perturbation.

    The instantaneous phase of a narrowband signal is the angle of its analytic signal (signal +
    j * Hilbert transform). It is sensitive to the band-pass filter used to isolate the band, to
    background noise and, above all, to low envelope segments, where the analytic signal passes
    near zero and the phase is undefined; phase jumps there have no physiological origin. The TFP
    method treats the phase as a Monte Carlo estimate [1, 2]: the signal is filtered pertnum times
    with randomly perturbed band-pass filters, the instantaneous parameters of each analytic signal
    are computed, and the results are averaged over the perturbations.

    Each perturbation:

    1. filters sig with bp_filter_complex_ma (order 6) at the center frequency f0 + 1e-6*U(-1, 1)
       Hz and the bandwidth bw_base + 0.1*U(0, 1) Hz;
    2. adds a narrowband dither (white noise filtered at f0, bw_base) whose SD is 1e-4 times the SD
       of that band-filtered signal (-80 dB), which keeps the analytic signal away from exact
       zeros;
    3. takes the Hilbert transform and computes the unwrapped phase, the instantaneous frequency
       (first difference of the phase times fs/(2*pi)) and the envelope (modulus).

    The dither is relative, so the outputs are scale-invariant: c * sig gives c * amp_avg and the
    same phase_avg and freq_avg (for the same random stream); its amplitude bias is about 1e-4
    relative. phase_est_tfp is the same method with the band, the perturbation ranges and the
    dither level as inputs. Typical use: phase and envelope of an EEG rhythm (e.g. alpha, f0 = 10
    Hz, bw_base = 4 Hz) or of an EMG/ERP band for phase locking analyses (pw_plv, tc_plv).

    Parameters
    ----------
    sig : array_like
        Single-channel signal: a 1-D array, a 1 x N row or an N x 1 column (used as a row). A
        matrix or a scalar is rejected (call phase_est once per channel). Any amplitude unit.
    fs : float
        Sampling frequency (Hz).
    f0 : float
        Center frequency of the pass band (Hz).
    bw_base : float
        Bandwidth of the pass band (Hz): the null-to-null width of the bp_filter_complex_ma pass
        band; the -3 dB width is about bw_base/5.
    pertnum : int, optional
        Number of perturbations (positive integer). Default 100 (also for None).

    Returns
    -------
    phase_avg : ndarray, shape (N,)
        Average unwrapped instantaneous phase (rad).
    freq_avg : ndarray, shape (N,)
        Average instantaneous frequency (Hz); the first sample is 0 (the phase difference is
        padded at the start).
    amp_avg : ndarray, shape (N,)
        Average instantaneous envelope (units of sig).
    analytic_sig_avg : ndarray, shape (N,), complex
        Average analytic signal (units of sig).

    Notes
    -----
    - The random draws use oset._compat.randn and rand (MATLAB's random streams; seed with
      oset.generic.random.rng for results identical to MATLAB).
    - An all-zero band signal gets no dither: its amplitude, phase and frequency are zero.
    - The phase is averaged after unwrapping; the average envelope is not the envelope of the
      average analytic signal.

    References
    ----------
    [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
        brain-computer interface systems," Physiological Measurement, vol. 38, no. 3,
        pp. 501-523, 2017. doi:10.1088/1361-6579/aa5bba
    [2] R. Sameni and E. Seraj, "A robust statistical framework for instantaneous
        electroencephalogram phase and frequency estimation and analysis," Physiological
        Measurement, vol. 38, no. 12, pp. 2141-2163, 2017. doi:10.1088/1361-6579/aa93a1

    Examples
    --------
    Alpha-band phase and envelope of a 10 Hz rhythm in noise (fs = 250 Hz):

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_est
    >>> fs = 250
    >>> t = np.arange(10 * fs) / fs
    >>> x = np.sin(2 * np.pi * 10 * t) + 0.5 * np.random.default_rng(0).standard_normal(t.size)
    >>> ph, fr, amp, _ = phase_est(x, fs, 10, 4, 50)
    >>> amp.shape
    (2500,)
    """
    # Inputs: pertnum defaults to 100; the signal must be a single channel
    pertnum = 100 if pertnum is None else int(pertnum)
    if np.isscalar(sig) or np.size(sig) == 1 or sum(d > 1 for d in np.shape(sig)) > 1:
        raise ValueError("***input signal has to be a single-channel vector (1 x N or N x 1)***")
    if not (np.isscalar(fs) and np.isscalar(f0) and np.isscalar(bw_base)):
        raise ValueError("fs, f0 and bw (bandwidth) values have to be scalars")
    x = np.asarray(sig, dtype=float).ravel()
    n = len(x)
    # TFP settings: filter order and perturbation ranges (fixed here; inputs of phase_est_tfp):
    # bandwidth bw_base + U(0, 0.1) Hz, center frequency f0 + U(-1e-6, 1e-6) Hz
    order, bw_base_dev, f0_dev = 6, 0.1, 1e-6
    dither_std = 1e-4  # dither SD relative to the band signal's SD (-80 dB)
    # Monte Carlo over pertnum perturbed band-pass filters
    analytic = np.zeros((pertnum, n), dtype=complex)
    phase = np.zeros((pertnum, n))
    freq = np.zeros((pertnum, n))
    amp = np.zeros((pertnum, n))
    for k in range(pertnum):
        # Random draws of this perturbation, in MATLAB's order (randn, rand, rand):
        # narrowband dither (white noise in the nominal band), bandwidth, center frequency
        dither = np.ravel(bp_filter_complex_ma(randn(1, n), f0 / fs, bw_base / fs, order))
        bw = bw_base + bw_base_dev * rand()
        f = f0 + f0_dev * (2 * rand() - 1)
        # Analytic signal of the perturbed band; the dither, scaled to 1e-4 of the band SD, keeps it
        # away from exact zeros
        band = np.ravel(bp_filter_complex_ma(x, f / fs, bw / fs, order))
        analytic[k] = hilbert(band + dither_std * np.std(band, ddof=1) * dither
                              / np.std(dither, ddof=1))  # relative dither
        # Instantaneous phase (unwrapped), frequency (first difference, first sample 0) and envelope
        phase[k] = np.unwrap(np.arctan2(analytic[k].imag, analytic[k].real))
        freq[k] = fs * np.diff(np.r_[phase[k, 0], phase[k]]) / (2 * np.pi)
        amp[k] = np.abs(analytic[k])
    # Average over the perturbations
    return phase.mean(axis=0), freq.mean(axis=0), amp.mean(axis=0), analytic.mean(axis=0)
