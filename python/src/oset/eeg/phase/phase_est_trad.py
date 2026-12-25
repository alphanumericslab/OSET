"""
phase_est_trad - Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow
bands (1 to max_f Hz) by the conventional analytic-signal approach.

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named Phase_Ex_Trad.
    Migrated into OSET in 2026 with these changes: snake_case name (Phase_Ex_Trad remains as a
    deprecated MATLAB wrapper), Python port; no elapsed-time printouts; the band filter is a
    lowpass FIR filter (passband WS/2 Hz, stopband WS Hz) whose delay is compensated (it was a
    bandpass filter from 0.2*WS to 0.8*WS Hz with an uncompensated delay); the bands are exactly
    1, ..., max_f Hz (ndft is ignored) and the amplitude is that of the band (it was half of
    it). Details under Revision History.

Revision History:
    2012: First release (MATLAB, Phase_Ex_Trad)
    2026: Renamed from Phase_Ex_Trad; Python port
    2026: Lowpass band filter (passband WS/2 Hz, stopband WS Hz; the band edges made it a
        bandpass filter from 0.2*WS to 0.8*WS Hz), bands at exactly 1, ..., max_f Hz (they were
        the nearest of ndft bins), filter delay compensated, amplitude of the band (it was half
        of it), as in MATLAB.

Authors:
    Esmaeil Seraj and Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import hilbert, lfilter

from oset._compat import empty, firpm, firpmord


def phase_est_trad(x, fs, WS=None, max_f=None, ndft=None):
    """Instantaneous phase, frequency and amplitude at 1, 2, ..., max_f Hz (conventional method).

    This is the conventional (unperturbed) estimator that the Z-PPP and TFP methods are compared
    with [1, 2]: a bank of narrowband filters followed by the analytic signal of each band. For
    each k = 1, 2, ..., max_f Hz:

    1. the signal is demodulated from k Hz to 0 Hz (multiplication by exp(-j*2*pi*k*t));
    2. it is lowpass filtered by a linear-phase Parks-McClellan FIR filter (passband 0 to WS/2 Hz
       with 0.1 dB ripple, stopband from WS Hz with 60 dB attenuation), i.e. the band
       k +/- WS/2 Hz is kept; the filter delay (half its even order) is compensated, so the
       phase has no lag;
    3. it is modulated back to k Hz; twice its real part is the real band-limited signal around
       k Hz, whose Hilbert transform gives the analytic signal of the band;
    4. the amplitude is the modulus, the phase the unwrapped angle, and the instantaneous
       frequency fs/(2*pi) times the first difference of the phase.

    With the default WS = 1 Hz adjacent bands touch, so the rows tile 0.5 to max_f + 0.5 Hz.
    Typical use: time-frequency phase maps of EEG rhythms (delta to beta) and the inputs of
    phase_features_single_ch, phase_features_multi_ch and plv_raw_sig ('Trad').

    Parameters
    ----------
    x : array_like
        Single-channel signal, a vector (any orientation; flattened), N samples (any amplitude
        unit).
    fs : float
        Sampling frequency (Hz).
    WS : float, optional
        Stopband edge (Hz) of the lowpass filter; its passband edge is WS/2, so each band is
        k +/- WS/2 Hz. Default 1 (adjacent 1-Hz bands touch).
    max_f : int, optional
        Highest band (Hz); max_f + WS must be below fs/2. Default 30.
    ndft : int, optional
        Ignored, kept for compatibility (the bands are exactly 1, ..., max_f Hz).

    Returns
    -------
    phase : ndarray, shape (max_f, N)
        Unwrapped instantaneous phase (rad); row k-1 is the band at k Hz.
    inst_freq : ndarray, shape (max_f, N)
        Instantaneous frequency (Hz); the last column is 0.
    amp : ndarray, shape (max_f, N)
        Instantaneous amplitude (units of x).

    Raises
    ------
    ValueError
        If max_f + WS >= fs/2.

    Notes
    -----
    The filter is long for narrow bands: about 5.4*fs/WS taps (e.g. 1359 taps at fs = 250 Hz
    and WS = 1 Hz), so the first and last ~2.7/WS seconds of the outputs are affected by the
    filter transients.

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
    Phase and amplitude of a 10 Hz alpha rhythm, read from row 9 (the band at 10 Hz):

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_est_trad
    >>> fs = 250
    >>> t = np.arange(20 * fs) / fs
    >>> noise = 0.2 * np.random.default_rng(0).standard_normal(t.size)
    >>> x = 2 * np.cos(2 * np.pi * 10 * t + 0.4) + noise
    >>> ph, f_inst, amp = phase_est_trad(x, fs, 1, 12)
    >>> bool(abs(np.median(amp[9]) - 2) < 0.1)
    True
    """
    # Inputs: defaults WS = 1 Hz and max_f = 30 Hz; the bands must stay below fs/2
    x = np.asarray(x, dtype=float).ravel()
    WS = 1.0 if empty(WS) else WS
    max_f = 30 if empty(max_f) else int(max_f)
    if max_f + WS >= fs / 2:
        raise ValueError(f"max_f + WS ({max_f + WS:g} Hz) must be below fs/2 ({fs / 2:g} Hz).")
    # Prototype lowpass filter (Parks-McClellan, linear phase): passband [0, WS/2] Hz, stopband
    # [WS, fs/2] Hz, 0.1 dB ripple and 60 dB attenuation; firpmord gives the order and weights
    rp, rs = 0.1, 60
    dev = [(10 ** (rp / 20) - 1) / (10 ** (rp / 20) + 1), 10 ** (-rs / 20)]
    n, fo, ao, w = firpmord([WS / 2, WS], [1, 0], dev, fs)
    n = n + n % 2  # even order: a delay of exactly n/2 samples
    b = firpm(n, fo, ao, w)
    delay = n // 2
    # Filter bank: demodulate each band k Hz to 0 Hz, lowpass, modulate back, analytic signal
    N = len(x)
    t = np.arange(N)
    amp = np.zeros((max_f, N))
    phase = np.zeros((max_f, N))
    for k in range(1, max_f + 1):
        # Causal FIR filtering, then a shift by the group delay n/2 (zero-padded tail): zero lag
        y = lfilter(b, 1, np.concatenate([np.exp(-1j * 2 * np.pi * k / fs * t) * x, np.zeros(delay)]))
        # Real band-limited signal around k Hz (2*: both spectral halves) and its analytic signal
        band = 2 * np.real(np.exp(1j * 2 * np.pi * k / fs * t) * y[delay:])
        analytic = hilbert(band)
        amp[k - 1] = np.abs(analytic)
        phase[k - 1] = np.unwrap(np.arctan2(analytic.imag, analytic.real))
    # Instantaneous frequency (Hz): first difference of the phase along time, last column 0
    inst_freq = np.hstack([np.diff(phase, axis=1), np.zeros((max_f, 1))]) * fs / 2 / np.pi
    return phase, inst_freq, amp
