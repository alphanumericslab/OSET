"""
phase_est_zppp - Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow
bands (1 to max_f Hz) by the zero-pole perturbation phase estimation method (Z-PPP).

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named Phase_Ex_ZPPP.
    Migrated into OSET in 2026 with these changes: snake_case name (Phase_Ex_ZPPP remains as a
    deprecated MATLAB wrapper), Python port; no elapsed-time printouts; the perturbation size is
    an input (pert_size) and the perturbations are conjugate-symmetric and zero-mean (they were
    hard-coded and one-sided); the filters are designed and applied in zero-pole-gain form and
    second-order sections, with the DC gain kept; the bands are exactly 1, ..., max_f Hz (ndft
    is ignored) and the amplitude is that of the band (it was half of it). Details under
    Revision History.

Revision History:
    2012: First release (MATLAB, Phase_Ex_ZPPP)
    2026: Renamed from Phase_Ex_ZPPP; Python port (MATLAB's random stream through
        oset._compat.rand)
    2026: Normalized, conjugate-symmetric, zero-mean perturbations of size pert_size (they were
        hard-coded and one-sided); design in zero-pole-gain form and filtering by second-order
        sections; DC gain kept; as in MATLAB.
    2026: Bands at exactly 1, ..., max_f Hz (they were the nearest of ndft bins: multiples of 5 Hz
        at fs = 1000 Hz with ndft = 100, so row 8 was the 10 Hz band); ndft ignored; amplitude of
        the band (it was half of it); as in MATLAB.

Authors:
    Esmaeil Seraj and Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import ellip, ellipord, zpk2sos

from oset._compat import cplxpair, empty, filtfilt_sos, rand


def phase_est_zppp(x, fs, WS=None, max_f=None, ndft=None, pertnum=None, pert_size=None):
    """Instantaneous phase, frequency and amplitude at 1, 2, ..., max_f Hz by Z-PPP.

    The phase of a narrowband EEG component depends on the filter used to isolate it, and phase
    jumps at low envelope are often artefacts of that filter rather than brain responses. Z-PPP
    [1] makes the estimate robust to the filter design by Monte Carlo averaging: the estimates
    are averaged over pertnum + 1 filters, the designed one and pertnum versions with randomly
    perturbed zeros and poles.

    The filter bank is that of phase_est_trad with an elliptic IIR lowpass prototype (passband
    edge WS/2 Hz with 0.1 dB ripple, stopband from WS Hz with 70 dB attenuation, minimum order
    from ellipord) applied forward and backward (zero phase, squared magnitude response). For
    each k = 1, 2, ..., max_f Hz the signal is demodulated from k Hz to 0 Hz, lowpass filtered
    (the band k +/- WS/2 Hz is kept) and modulated back; the result, doubled, is the analytic
    signal of the band (the lowpass removes the image at -2k Hz, so no Hilbert transform is
    needed).

    The perturbations are conjugate symmetric (the filters stay real) and zero mean, and their
    size is set by pert_size:

    - every complex pole pair (p, conj(p)) moves by (d, conj(d)), with |d| = pert_size*(1 - |p|)
      and a random phase; a real pole moves along the real axis by +/- pert_size*(1 - |p|)
      (random sign). The poles stay inside the unit circle (stable filters) for pert_size < 1;
    - every complex zero pair (on the unit circle) rotates by +/- pert_size times its angular
      distance to the passband edge (random sign); the zeros stay on the unit circle and outside
      the passband for pert_size < 1 (a zero near the stopband edge may move into the transition
      band); real zeros are not moved;
    - the gain is adjusted so that the DC gain equals that of the designed filter.

    The filters are designed and applied in zero-pole-gain form and second-order sections, which
    stays accurate for the very narrow bands (WS/fs of the order of 1e-3) used on EEG. Typical
    use: robust phase of EEG rhythms for phase-resetting, phase-locking and BCI features
    (phase_features_single_ch, phase_features_multi_ch, plv_raw_sig 'ZPPP').

    Parameters
    ----------
    x : array_like
        Single-channel signal, a vector (any orientation; flattened), N samples (any amplitude
        unit).
    fs : float
        Sampling frequency (Hz).
    WS : float, optional
        Stopband edge (Hz) of the lowpass prototype; its passband edge is WS/2, so each band is
        k +/- WS/2 Hz. Default 1.
    max_f : int, optional
        Highest band (Hz); max_f + WS must be below fs/2. Default 30.
    ndft : int, optional
        Ignored, kept for compatibility (the bands are exactly 1, ..., max_f Hz).
    pertnum : int, optional
        Number of perturbed filters (0 uses the designed filter only). Default 100.
    pert_size : float, optional
        Normalized size of the perturbations, in [0, 1): the fraction of the distance of each pole
        to the unit circle, and of each zero to the passband edge, by which they are moved.
        Default 0.25.

    Any optional input given as None (or empty) takes its default.

    Returns
    -------
    phase : ndarray, shape (max_f, N)
        Average unwrapped instantaneous phase (rad); row k-1 is the band at k Hz.
    inst_freq : ndarray, shape (max_f, N)
        Instantaneous frequency (Hz) of the average phase; the last column is 0.
    amp : ndarray, shape (max_f, N)
        Average instantaneous amplitude (units of x).

    Raises
    ------
    ValueError
        If pert_size is outside [0, 1) or max_f + WS >= fs/2.

    Notes
    -----
    - The random draws use oset._compat.rand (MATLAB's random stream; seed with oset.generic.random.rng
      for results identical to MATLAB).
    - The run time grows as (pertnum + 1)*max_f forward-backward passes; for a single band of
      interest set max_f to it and read the last row.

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
    Robust phase of a 10 Hz alpha rhythm in noise (fs = 250 Hz), row 9 (the band at 10 Hz):

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_est_zppp
    >>> fs = 250
    >>> t = np.arange(20 * fs) / fs
    >>> noise = 0.5 * np.random.default_rng(0).standard_normal(t.size)
    >>> x = 2 * np.cos(2 * np.pi * 10 * t + 0.4) + noise
    >>> ph, f_inst, amp = phase_est_zppp(x, fs, 1, 10, None, 20)
    >>> bool(abs(np.median(f_inst[9]) - 10) < 0.05)
    True
    """
    # Inputs: defaults WS = 1 Hz, max_f = 30 Hz, pertnum = 100, pert_size = 0.25
    x = np.asarray(x, dtype=float).ravel()
    WS = 1.0 if empty(WS) else WS
    max_f = 30 if empty(max_f) else int(max_f)
    pertnum = 100 if empty(pertnum) else int(pertnum)
    pert_size = 0.25 if empty(pert_size) else float(pert_size)
    if not 0 <= pert_size < 1:
        raise ValueError("pert_size must be in [0, 1).")
    if max_f + WS >= fs / 2:
        raise ValueError(f"max_f + WS ({max_f + WS:g} Hz) must be below fs/2 ({fs / 2:g} Hz).")
    # Elliptic lowpass prototype in zero-pole-gain form (minimum order for 0.1 dB ripple and
    # 70 dB attenuation)
    rp, rs = 0.1, 70
    order, cutoff = ellipord(WS / 2 / (fs / 2), WS / (fs / 2), rp, rs)
    z, p, k = ellip(order, rp, rs, cutoff, output="zpk")
    z, p = cplxpair(z), cplxpair(p)  # conjugate pairs adjacent, real ones last
    dc_gain = np.real(k * np.prod(1 - z) / np.prod(1 - p))  # H(1), kept by every perturbed filter
    theta_pass = np.pi * cutoff  # passband edge (rad/sample)
    # Perturbed filters: conjugate-symmetric, zero-mean moves of zeros and poles of size pert_size
    filters = [(z, p, k)]
    for _ in range(pertnum):
        # Poles: a random move of pert_size times the distance to the unit circle (stays stable)
        new_p = p.copy()
        ii = 0
        while ii < len(p):
            r = pert_size * (1 - abs(p[ii]))  # fraction of the distance to the unit circle
            if np.imag(p[ii]) != 0:  # a conjugate pair: random phase, conjugate symmetric
                new_p[ii] = p[ii] + r * np.exp(1j * 2 * np.pi * rand())
                new_p[ii + 1] = np.conj(new_p[ii])
                ii += 2
            else:  # a real pole: along the real axis
                new_p[ii] = p[ii] + r * np.sign(rand() - 0.5)
                ii += 1
        # Zeros: rotate each conjugate pair towards or away from the passband edge (stays outside
        # the passband)
        new_z = z.copy()
        ii = 0
        while ii < len(z):
            if np.imag(z[ii]) != 0:  # a pair on the unit circle: rotate it
                theta = abs(np.angle(z[ii]))
                theta = theta + pert_size * (theta - theta_pass) * np.sign(rand() - 0.5)
                new_z[ii] = abs(z[ii]) * np.exp(-1j * theta)  # cplxpair order: negative imag first
                new_z[ii + 1] = np.conj(new_z[ii])
                ii += 2
            else:
                ii += 1  # real zeros (z = -1) are kept
        # Same DC gain as the designed filter
        filters.append((new_z, new_p, dc_gain * np.real(np.prod(1 - new_p) / np.prod(1 - new_z))))
    # Filter bank for each filter: the band at k Hz (k = 1, ..., max_f) by demodulation, zero-phase
    # lowpass filtering and remodulation; amplitudes and unwrapped phases summed over the filters
    t = np.arange(len(x))
    amp = np.zeros((max_f, len(x)))
    phase = np.zeros((max_f, len(x)))
    for zj, pj, kj in filters:
        sos = zpk2sos(zj, pj, kj)
        for k in range(1, max_f + 1):
            xx = np.exp(-1j * 2 * np.pi * k / fs * t) * x  # the band at k Hz shifted to 0 Hz
            # Zero-phase filtering of the real and imaginary parts (the filter is real)
            y = filtfilt_sos(sos, 1, xx.real) + 1j * filtfilt_sos(sos, 1, xx.imag)
            analytic = 2 * np.exp(1j * 2 * np.pi * k / fs * t) * y  # 2*: the band amplitude
            amp[k - 1] += np.abs(analytic)
            phase[k - 1] += np.unwrap(np.arctan2(analytic.imag, analytic.real))
    # Averages over the filters (also for pertnum = 0)
    amp /= pertnum + 1
    phase /= pertnum + 1
    # Instantaneous frequency (Hz) of the average phase: first difference along time, last column 0
    inst_freq = np.hstack([np.diff(phase, axis=1), np.zeros((max_f, 1))]) * fs / 2 / np.pi
    return phase, inst_freq, amp
