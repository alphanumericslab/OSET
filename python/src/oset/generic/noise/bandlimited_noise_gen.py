"""
bandlimited_noise_gen - Generate band-limited Gaussian noise of unit variance.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np

from oset._compat import randn, std
from oset.generic.filters.butterworth_filter_zero_phase import butterworth_filter_zero_phase


def bandlimited_noise_gen(num_samples, fs, f_low, f_high, order=2, transient_cycles=3.0):
    """Generate band-limited Gaussian noise of unit variance.

    White Gaussian noise is band-pass filtered by a zero-phase Butterworth filter
    (butterworth_filter_zero_phase), the filter transients at both ends are discarded, and the
    result is normalized to zero mean and unit standard deviation. Such a noise is a test
    signal with a known spectral support for spectral, coherence, delay and modal analyses,
    for example the low-frequency (0.04-0.15 Hz) and high-frequency (0.15-0.4 Hz) components
    of a heart rate series.

    Parameters
    ----------
    num_samples : int
        Number of samples (at least 2).
    fs : float
        Sampling frequency (Hz).
    f_low, f_high : float
        Lower and upper -3 dB edges of the band (Hz), 0 < f_low < f_high < fs/2.
    order : int, optional
        Order of the Butterworth band-pass filter, applied forward and backward (the magnitude
        response is squared: -6 dB at the edges). Default 2.
    transient_cycles : float, optional
        Length of the segment discarded at each end, in periods of f_low (unitless): the noise
        is generated with ceil(transient_cycles fs / f_low) more samples on each side, which
        absorb the transients of the filter. Default 3.

    Returns
    -------
    y : ndarray
        Noise (1-D, num_samples; unitless), with zero mean and unit sample standard deviation
        (N-1 normalization, as MATLAB std): multiply by the wanted standard deviation, in the
        wanted units.

    Raises
    ------
    ValueError
        If num_samples is not an integer of at least 2, or the band is not inside (0, fs/2).

    Notes
    -----
    The random numbers come from the OSET generator (oset._compat.randn): set
    oset.generic.random.rng beforehand for a reproducible realization. The MATLAB
    bandlimited_noise_gen gives the same output from the same normal draws (MATLAB's randn
    stream itself differs from NumPy's).

    Examples
    --------
    One minute of noise in the 5-10 Hz band, sampled at 100 Hz:

    >>> from oset.generic.random import rng
    >>> rng(0)
    >>> y = bandlimited_noise_gen(6000, 100.0, 5.0, 10.0)
    >>> y.shape
    (6000,)
    """
    if isinstance(num_samples, bool) or not isinstance(num_samples, (numbers.Integral, numbers.Real)) \
            or num_samples != np.round(num_samples) or num_samples < 2:
        raise ValueError("num_samples must be an integer of at least 2.")
    if not 0 < f_low < f_high < fs / 2:
        raise ValueError("The band must satisfy 0 < f_low < f_high < fs/2.")
    num_samples = int(num_samples)

    # Extra samples at both ends, where the zero-phase filter has not settled
    pad = int(np.ceil(transient_cycles * fs / f_low))

    # White noise, shaped by the band-pass filter
    w = randn(num_samples + 2 * pad)
    y = np.ravel(butterworth_filter_zero_phase(w, fs, [f_low, f_high], "bandpass", order))
    y = y[pad:pad + num_samples]

    # Zero mean and unit standard deviation of this realization
    return (y - np.mean(y)) / std(y)
