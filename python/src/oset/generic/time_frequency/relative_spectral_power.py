"""
relative_spectral_power - Fraction of the power of each channel concentrated in narrow
bands around given frequencies (notch-filter residual power over the total channel power).

Revision History:
    2022: First release
    2023: Renamed from deprecated version RelativeSpectralPower()
    2026: Python implementation
    2026 (v5.1.0): An N x 1 column is one channel (it was read as N channels of one sample, which
        the zero-phase filter rejects)

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt, iirnotch


def relative_spectral_power(x, fs, freqs, Q_factor):
    """Fraction of the power of each channel concentrated in narrow bands around given frequencies.

    For each channel and each frequency ``freqs[k]``, measures the power of the signal in
    a narrow band around ``freqs[k]`` relative to the total channel power. The narrow-band
    component is obtained as the residual of a notch filter: ``x`` is notch-filtered at
    ``freqs[k]`` with quality factor ``Q_factor[k]`` (bandwidth
    ``freqs[k] / Q_factor[k]``), applied forward and backward (zero-phase, ``filtfilt``),
    and the difference ``x - notch(x)`` keeps only the band that the notch removed
    (frequency response ``1 - |H_notch|^2``). The ratio is
    ``sum(residual^2) / sum(x^2)`` per channel. A typical use is quantifying powerline
    interference (50/60 Hz and harmonics) in ECG or EEG recordings.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples); a vector (1-D, 1 x N or N x 1) is one channel.
    fs : float
        Sampling frequency (Hz).
    freqs : array_like
        ``N`` frequencies (Hz, ``0 < freqs < fs / 2``) at which the relative powers are
        calculated.
    Q_factor : float or array_like
        Quality factor(s) of the notch filters (bandwidth = frequency / Q); a scalar is
        used for all frequencies, otherwise ``N`` values.

    Returns
    -------
    ratios : ndarray
        Relative power of each band to the total channel power (channels x N), normally
        between 0 and 1 (dimensionless).

    Notes
    -----
    The bands are measured separately for each frequency and may overlap, so the sum of
    the ratios over frequencies can exceed 1. Because of the forward-backward filtering,
    the effective band is narrower than the -3 dB bandwidth ``freqs[k] / Q_factor[k]`` of
    the single notch. A higher ``Q_factor`` gives a narrower band, which isolates a line
    component (e.g. mains) better from the broadband biosignal around it but needs a
    longer record for the filter transients to decay.
    """
    x2 = np.atleast_2d(np.asarray(x, dtype=float))
    if x2.shape[1] == 1 and x2.shape[0] > 1:
        x2 = x2.T  # a column vector is one channel
    freqs = np.atleast_1d(np.asarray(freqs, dtype=float)).ravel()
    # A scalar Q applies to every frequency
    Q = np.broadcast_to(np.asarray(Q_factor, dtype=float).ravel(), freqs.shape) \
        if np.size(Q_factor) == 1 else np.asarray(Q_factor, dtype=float).ravel()
    power = np.sum(x2**2, axis=1)  # total energy of each channel
    ratios = np.zeros((x2.shape[0], len(freqs)))
    for k, f in enumerate(freqs):
        # Second-order notch at f; frequency and -3 dB bandwidth (f / Q) normalized by Nyquist
        W = f / (fs / 2)
        b, a = iirnotch(W, W / Q[k])
        # Zero-phase notch along time; the residual is the narrow-band component around f
        mains = x2 - filtfilt(b, a, x2, axis=1)
        ratios[:, k] = np.sum(mains**2, axis=1) / power  # band energy over total energy
    return ratios
