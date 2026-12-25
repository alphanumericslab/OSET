"""
bp_filter_complex_equiripple - Bandpass filtering by an equiripple FIR (Parks-McClellan) lowpass
prototype and complex frequency shifts.

Revision History:
    2014: First release
    2023: Renamed from deprecated version BPFilter6()
    2026: Python implementation

Authors:
    Reza Sameni, 2014-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import firpm, firpmord


def bp_filter_complex_equiripple(x, fc, bw, factor):
    """Bandpass filtering by an equiripple FIR lowpass prototype and complex frequency shifts.

    A linear-phase equiripple (Parks-McClellan) lowpass FIR filter h of half-bandwidth bw/2 is
    designed once. The signal is shifted by -fc (multiplication by exp(-j 2 pi fc n)), so that
    its band around +fc moves to baseband, lowpass filtered by h and shifted back; the same is
    done with +fc for the mirror band around -fc. The real part of the sum of the two paths is
    the bandpass-filtered signal, with unit passband gain at fc. The center frequency is changed
    without redesigning the filter, which makes it convenient for narrow bands at an arbitrary
    frequency (e.g. a band around a physiological rhythm).

    The prototype is designed by firpmord/firpm (unit sampling frequency) with the passband edge
    factor*bw/2, the stopband edge bw/(2*factor), a passband deviation of 0.001 and a stopband
    deviation of 0.1 (about -20 dB). The filtering is causal, so the output is delayed by the
    group delay of h, (len(h) - 1)/2 samples.

    Parameters
    ----------
    x : array_like
        Input data, a vector (one channel) or a matrix (channels x samples). Any amplitude unit.
    fc : float
        Center frequency, normalized by the sampling frequency (fc*fs Hz).
    bw : float
        Bandwidth, normalized by the sampling frequency.
    factor : float
        Sharpness of the filter transition, 0 < factor < 1: the transition band runs from
        factor*bw/2 to bw/(2*factor) around the center; values close to 1 give a sharp
        transition and a long filter.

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
    x2 = np.atleast_2d(x)
    n = np.arange(x2.shape[1])
    # Equiripple lowpass prototype of half-bandwidth bw/2 (unit sampling frequency): passband
    # deviation 0.001, stopband deviation 0.1.
    nn, fo, mo, wts = firpmord([factor * bw / 2, bw / 2 / factor], [1, 0], [0.001, 0.1], 1)
    h = firpm(nn, fo, mo, wts)
    # Complex exponentials that shift the spectrum by -fc (w) and +fc (v).
    w = np.exp(-1j * 2 * np.pi * fc * n)
    v = np.exp(1j * 2 * np.pi * fc * n)
    # Band around +fc (shift to baseband, lowpass, shift back) plus its mirror around -fc: the
    # real bandpass signal, unit gain at fc; real() removes the rounding residue.
    y = np.real(lfilter(h, 1, x2 * w, axis=1) * v + lfilter(h, 1, x2 * v, axis=1) * w)
    return y.reshape(x.shape)
