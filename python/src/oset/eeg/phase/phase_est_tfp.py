"""
phase_est_tfp - Instantaneous phase, frequency and amplitude of a signal in one band by the transfer
function perturbation (TFP) method.

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named Phase_Ex_TFP.
    Migrated into OSET in 2026 with these changes: snake_case name (Phase_Ex_TFP remains as a
    deprecated MATLAB wrapper), Python port; calls bp_filter_complex_ma (formerly BPFilter5);
    averages over the perturbations along dimension 1 (pertnum = 1 gave scalars); dither_std is
    relative to the SD of the band-filtered signal (it was an absolute level). Details under
    Revision History.

Revision History:
    2012: First release (MATLAB, Phase_Ex_TFP)
    2026: Renamed from Phase_Ex_TFP; Python port (MATLAB's random streams through oset._compat)
    2026: dither_std is relative to the SD of the band-filtered signal (it was an absolute level,
        so at a signal scale of 1e-5 the amplitude was about 12 times too large).

Authors:
    Esmaeil Seraj and Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import hilbert

from oset._compat import empty, rand, randn
from oset.generic.filters.bp_filter_complex_ma import bp_filter_complex_ma


def phase_est_tfp(x, fs, f0=None, bw_base=None, f0_dev=None, bw_base_dev=None, dither_std=None, pertnum=None):
    """Instantaneous phase, frequency and amplitude in one band by transfer function perturbation.

    The instantaneous phase of a narrowband signal, the angle of its analytic signal, depends on
    the band-pass filter used to isolate the band and on the background noise, and is unreliable
    where the envelope is low (the analytic signal passes near zero). The TFP method treats the
    phase as a Monte Carlo estimate [2]: the signal is filtered by pertnum band-pass filters
    (bp_filter_complex_ma, zero-phase, order 6) with randomly perturbed center frequency
    (f0 + f0_dev*U(-1, 1)) and bandwidth (bw_base + bw_base_dev*U(0, 1)), a narrowband dither
    (white noise filtered in the nominal band, SD dither_std times the SD of the band signal) is
    added to keep the analytic signal away from exact zeros, and the unwrapped phase,
    instantaneous frequency (first difference of the phase times fs/(2*pi)) and amplitude
    (modulus) of the analytic signals (Hilbert transform) are averaged over the perturbations.
    The spread over the perturbations reflects how much the phase depends on the filter;
    averaging removes phase jumps that are artefacts of a single filter. phase_est is the same
    method with the perturbation ranges and dither level fixed.

    Parameters
    ----------
    x : array_like
        Single-channel signal, a vector (any orientation; flattened; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    f0 : float, optional
        Center frequency of the band (Hz). Default 10.
    bw_base : float, optional
        Bandwidth (Hz): the null-to-null width of the bp_filter_complex_ma pass band (moving
        averages of round(2*fs/bw_base) samples); the -3 dB width is about bw_base/5 (4 Hz: about
        f0 +/- 0.4 Hz). Default 4.
    f0_dev : float, optional
        Center frequency perturbation range (Hz): f0 + f0_dev*U(-1, 1). Default 1e-6.
    bw_base_dev : float, optional
        Bandwidth perturbation range (Hz): bw_base + bw_base_dev*U(0, 1). Default 0.1.
    dither_std : float, optional
        Dither level relative to the band signal: the SD of the narrowband dither is dither_std
        times the SD of the band-filtered x (dimensionless). Default 1e-4 (-80 dB: keeps the
        analytic signal away from exact zeros, where the phase is undefined, with an amplitude
        bias of about 1e-4 relative).
    pertnum : int, optional
        Number of perturbed filters. Default 100.

    Any optional input given as None (or empty) takes its default.

    Returns
    -------
    phase : ndarray, shape (N,)
        Average unwrapped instantaneous phase (rad).
    freq : ndarray, shape (N,)
        Average instantaneous frequency (Hz); the first sample is 0.
    amp : ndarray, shape (N,)
        Average instantaneous amplitude (units of x).

    Notes
    -----
    - The dither is relative, so the outputs are scale-invariant: c * x gives c * amp and the
      same phase and freq (for the same random stream). An all-zero band signal gets no dither
      (zero amplitude, phase and frequency).
    - The random draws use oset._compat.randn and rand (MATLAB's random streams; seed with
      oset.generic.random.rng for results identical to MATLAB).

    References
    ----------
    [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
        brain-computer interface systems," Physiological Measurement, vol. 38, no. 3,
        pp. 501-523, 2017. doi:10.1088/1361-6579/aa5bba
    [2] R. Sameni and E. Seraj, "A robust statistical framework for instantaneous
        electroencephalogram phase and frequency estimation and analysis," Physiological
        Measurement, vol. 38, no. 12, pp. 2141-2163, 2017. doi:10.1088/1361-6579/aa93a1
    [3] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB Toolbox - User Guide
        Version 2.3," arXiv:1610.02249, 2016. https://arxiv.org/abs/1610.02249

    Examples
    --------
    Alpha-band phase and amplitude of an EEG-like signal (fs = 173.61 Hz):

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_est_tfp
    >>> fs = 173.61
    >>> t = np.arange(int(20 * fs)) / fs
    >>> rng = np.random.default_rng(0)
    >>> alpha = 30 * np.sin(2 * np.pi * 10 * t + 0.3 * np.sin(2 * np.pi * 0.2 * t))
    >>> x = alpha + 20 * rng.standard_normal(t.size)
    >>> ph, fr, amp = phase_est_tfp(x, fs, 10, 4, pertnum=50)
    >>> ph.shape
    (3472,)
    """
    x = np.asarray(x, dtype=float).ravel()
    # Inputs: defaults for the band (alpha), the perturbations and the dither
    f0 = 10.0 if empty(f0) else f0
    bw_base = 4.0 if empty(bw_base) else bw_base
    f0_dev = 1e-6 if empty(f0_dev) else f0_dev
    bw_base_dev = 0.1 if empty(bw_base_dev) else bw_base_dev
    dither_std = 1e-4 if empty(dither_std) else dither_std
    pertnum = 100 if empty(pertnum) else int(pertnum)
    order = 6
    n = len(x)
    # Monte Carlo over pertnum perturbed band-pass filters
    phase = np.zeros((pertnum, n))
    freq = np.zeros((pertnum, n))
    amp = np.zeros((pertnum, n))
    for k in range(pertnum):
        # Random draws of this perturbation, in MATLAB's order (randn, rand, rand):
        # narrowband dither (white noise in the nominal band), bandwidth, center frequency
        dither = np.ravel(bp_filter_complex_ma(np.ravel(randn(1, n)), f0 / fs, bw_base / fs, order))
        bw = bw_base + bw_base_dev * rand()
        f = f0 + f0_dev * (2 * rand() - 1)
        # Analytic signal of the perturbed band; the dither, scaled to dither_std times the band SD,
        # keeps it away from exact zeros
        band = np.ravel(bp_filter_complex_ma(x, f / fs, bw / fs, order))
        z = hilbert(band + dither_std * np.std(band, ddof=1) * dither / np.std(dither, ddof=1))  # relative dither
        # Instantaneous phase (unwrapped), frequency (first difference, first sample 0), amplitude
        phase[k] = np.unwrap(np.arctan2(z.imag, z.real))
        freq[k] = fs * np.diff(np.concatenate([[phase[k, 0]], phase[k]])) / (2 * np.pi)
        amp[k] = np.abs(z)
    # Average over the perturbations
    return phase.mean(axis=0), freq.mean(axis=0), amp.mean(axis=0)
