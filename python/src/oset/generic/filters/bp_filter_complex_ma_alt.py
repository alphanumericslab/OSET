"""
bp_filter_complex_ma_alt - Bandpass filter using a multi-stage moving average
filter with frequency shifting (alternative implementation of
bp_filter_complex_ma, with a larger group delay).

Revision History:
    2010: First release
    2023: Speedup and renamed from deprecated version BPFilter4()
    2026: Python implementation
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and gave wrong values).

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround


def bp_filter_complex_ma_alt(x, fc, bw, order):
    """Cascaded-MA bandpass filter with complex frequency shifting.

    The band around fc is shifted to DC by multiplying the signal with exp(-j 2 pi fc n), lowpass
    filtered by a cascade of ``order`` moving averages (MA) of length L = round(2/bw), and shifted
    back with exp(+j 2 pi fc n). The same is done for the mirror band around -fc, and the two
    branches are added, which gives a real signal. The whole chain is a linear time-invariant real
    FIR bandpass filter with impulse response

        g[k] = 2 h[k] cos(2 pi fc k),

    where h is the cascaded-MA impulse response (ones(L)/L convolved with itself order-1 times).
    Its frequency response is H(f - fc) + H(f + fc), with H the cascaded-MA lowpass response: one
    at fc and zero at the first nulls fc +/- 1/L, about fc +/- bw/2, up to the leakage H(2*fc) of
    the mirror band, so bw is the null-to-null bandwidth. Higher orders lower the sidelobes
    (sinc^order response) and narrow the -3 dB bandwidth (the nulls stay at fc +/- 1/L). Unlike ``bp_filter_complex_ma``, which alternates forward and backward passes, all
    the MA stages run forward here (causal filter), so the magnitude response is the same but the
    output is delayed by order*(L-1)/2 samples.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    fc, bw : float
        Center frequency and bandwidth normalized by the sampling frequency (Hz / fs).
    order : int
        MA filter order (number of cascaded MA stages, >= 1).

    Returns
    -------
    y : ndarray
        Filtered data, same shape as ``x``. Units of x.

    Notes
    -----
    The filter is causal with a linear phase: group delay order*(L-1)/2 samples. The first
    order*(L-1) samples are the filter transient (zero initial conditions). For fc < bw/2 (or
    fc > 1/2 - bw/2) the two mirror bands overlap and the gain near DC (or Nyquist) exceeds one
    (two at fc = 0).
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    N = x2.shape[1]
    L = mround(2 / bw)  # MA length (first null at 1/L ~ bw/2); MATLAB rounding
    # Cascaded-MA impulse response
    h0 = np.ones(L) / L
    h = h0
    for _ in range(order - 1):
        h = np.convolve(h0, h)
    # Frequency-shifting exponentials
    n = np.arange(N)
    w = np.exp(-1j * 2 * np.pi * fc * n)
    v = np.exp(1j * 2 * np.pi * fc * n)
    # Positive-frequency branch (shift down, lowpass, shift up) plus its mirror; the sum is real
    y = np.real(lfilter(h, 1, x2 * w, axis=1) * v + lfilter(h, 1, x2 * v, axis=1) * w)
    return y.reshape(x.shape)
