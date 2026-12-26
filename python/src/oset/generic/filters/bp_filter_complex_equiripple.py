"""
bp_filter_complex_equiripple - Bandpass filtering by an equiripple FIR (Parks-McClellan) lowpass
prototype and complex frequency shifts.

Revision History:
    2014: First release
    2023: Renamed from deprecated version BPFilter6()
    2026: Python implementation
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels).
    2026 (v5.1.0): The passband and stopband deviations of the prototype are optional inputs
        (passband_dev, stopband_dev; defaults 0.001 and 0.1, the former fixed values). Help: the
        gain at fc is 1 within the stopband deviation (about 0.99 to 1.06 with the default), not
        exactly 1.

Authors:
    Reza Sameni, 2014-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import empty, firpm, firpmord

PASSBAND_DEV = 0.001  # default deviation of the prototype gain from 1 in the passband
STOPBAND_DEV = 0.1  # default gain of the prototype in the stopband (-20 dB)


def bp_filter_complex_equiripple(x, fc, bw, factor, passband_dev=None, stopband_dev=None):
    """Bandpass filtering by an equiripple FIR lowpass prototype and complex frequency shifts.

    A linear-phase equiripple (Parks-McClellan) lowpass FIR filter h of half-bandwidth bw/2 is
    designed once. The signal is shifted by -fc (multiplication by exp(-j 2 pi fc n)), so that
    its band around +fc moves to baseband, lowpass filtered by h and shifted back; the same is
    done with +fc for the mirror band around -fc. The real part of the sum of the two paths is
    the bandpass-filtered signal. Its gain at fc is 1 within the deviations of the prototype: the
    path centered at -fc sees a component at fc at the distance 2*fc, in the stopband of h, and
    its residue (at most stopband_dev) adds to the passband path. With the default
    stopband_dev = 0.1 the gain at fc is between about 0.99 and 1.06, depending on fc; a smaller
    stopband_dev (e.g. 0.001: within 1 %) gives a gain closer to 1 with a longer filter. The
    center frequency is changed without redesigning the filter, which makes it convenient for narrow bands at an arbitrary
    frequency (e.g. a band around a physiological rhythm).

    The prototype is designed by firpmord/firpm (unit sampling frequency) with the passband edge
    factor*bw/2, the stopband edge bw/(2*factor), a passband deviation passband_dev (default
    0.001) and a stopband deviation stopband_dev (default 0.1, about -20 dB), both as amplitude
    ratios. The filtering is causal, so the output is delayed by the
    group delay of h, (len(h) - 1)/2 samples.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    fc : float
        Center frequency, normalized by the sampling frequency (fc*fs Hz).
    bw : float
        Bandwidth, normalized by the sampling frequency.
    factor : float
        Sharpness of the filter transition, 0 < factor < 1: the transition band runs from
        factor*bw/2 to bw/(2*factor) around the center; values close to 1 give a sharp
        transition and a long filter.
    passband_dev : float or None, optional
        Maximum deviation of the prototype gain from 1 in its passband (amplitude ratio, > 0;
        None for the default 0.001).
    stopband_dev : float or None, optional
        Maximum gain of the prototype in its stopband (amplitude ratio, > 0; None for the default
        0.1, i.e. -20 dB). It bounds the leakage outside the band and the error of the gain at fc.

    Returns
    -------
    y : ndarray
        Filtered data (real), same shape as ``x``. Units of x.

    Examples
    --------
    8 to 12 Hz (alpha band) of an EEG channel sampled at fs = 250 Hz:

    >>> y = bp_filter_complex_equiripple(eeg, 10 / 250, 4 / 250, 0.8)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    n = np.arange(x2.shape[1])
    # Equiripple lowpass prototype of half-bandwidth bw/2 (unit sampling frequency) with the given
    # passband and stopband deviations.
    passband_dev = PASSBAND_DEV if empty(passband_dev) else passband_dev
    stopband_dev = STOPBAND_DEV if empty(stopband_dev) else stopband_dev
    if not (np.ndim(passband_dev) == 0 and passband_dev > 0 and np.ndim(stopband_dev) == 0
            and stopband_dev > 0):
        raise ValueError("passband_dev and stopband_dev must be positive scalars")
    nn, fo, mo, wts = firpmord([factor * bw / 2, bw / 2 / factor], [1, 0],
                               [passband_dev, stopband_dev], 1)
    h = firpm(nn, fo, mo, wts)
    # Complex exponentials that shift the spectrum by -fc (w) and +fc (v).
    w = np.exp(-1j * 2 * np.pi * fc * n)
    v = np.exp(1j * 2 * np.pi * fc * n)
    # Band around +fc (shift to baseband, lowpass, shift back) plus its mirror around -fc: the
    # real bandpass signal; real() removes the rounding residue.
    y = np.real(lfilter(h, 1, x2 * w, axis=1) * v + lfilter(h, 1, x2 * v, axis=1) * w)
    return y.reshape(x.shape)
