"""
bp_filter_complex_ma_fixed_tap - Complex bandpass filter by an N-tap moving average and complex
frequency shifts.

Revision History:
    2008: First release
    2023: Renamed from deprecated version BPFilterComplex()
    2026: Python implementation
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels).

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter


def bp_filter_complex_ma_fixed_tap(x, w0, N):
    """Complex bandpass filter by an N-tap moving average and complex frequency shifts.

    The signal is shifted by -w0 in frequency (multiplication by exp(-j 2 pi w0 n)), so that its
    band around +w0 moves to baseband, averaged over N samples (a lowpass filter with the
    response sin(pi f N)/(N sin(pi f)), zeros at multiples of 1/N and a -3 dB half-width of
    about 0.44/N), and shifted back by +w0. The result is a one-sided (complex) bandpass signal
    that keeps the band around +w0 and attenuates the mirror band around -w0 by the
    moving-average sidelobes (fully when 2*w0 is a multiple of 1/N). For a sinusoid of
    amplitude A at w0, abs(y) = A/2: 2*abs(y) is the amplitude envelope and angle(y) the phase of
    the component at w0 (e.g. of the power-line interference), and real(y) is the real bandpass
    signal at half its amplitude. The moving average is causal, so the output is delayed by
    (N - 1)/2 samples.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    w0 : float
        Center frequency, normalized by the sampling frequency (w0*fs Hz).
    N : int
        Number of moving average taps (a larger N gives a narrower band).

    Returns
    -------
    y : ndarray of complex
        Filtered (complex) data, same shape as ``x``. Units of x.

    Examples
    --------
    Envelope of the 50 Hz power-line component of an ECG at fs = 1000 Hz, averaged over 10
    periods:

    >>> env = 2 * np.abs(bp_filter_complex_ma_fixed_tap(ecg, 50 / 1000, 200))  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    # Shift the band around +w0 to baseband, average over N samples, shift back to w0.
    e = np.exp(-1j * 2 * np.pi * w0 * np.arange(x2.shape[1]))
    u = lfilter(np.ones(N), N, x2 * e, axis=1)
    return (u * np.conj(e)).reshape(x.shape)
