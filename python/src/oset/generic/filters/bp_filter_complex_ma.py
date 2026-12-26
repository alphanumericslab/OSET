"""
bp_filter_complex_ma - Zero-phase bandpass filter from cascaded moving averages applied to
frequency-shifted signals.

Revision History:
    2010: First release.
    2023: Speedup and renamed from deprecated version BPFilter5().
    2026: Python port.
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


def bp_filter_complex_ma(x, fc, bw, order):
    """Zero-phase bandpass filter from cascaded moving averages applied to frequency-shifted signals.

    A moving-average (MA) filter of length L = round(2/bw) is a lowpass filter whose first
    spectral zero is at 1/L, about bw/2 (normalized frequency). The bandpass filter is obtained by
    complex frequency shifting: the input is multiplied by exp(-j 2 pi fc n), which moves the band
    around +fc to DC, lowpass filtered with the MA cascade and shifted back by exp(+j 2 pi fc n);
    the band around -fc is processed in the same way with the opposite shifts. The sum of the two
    branches is real for a real input (the branches are complex conjugates), and the result is a
    bandpass filter centered at fc with unit gain at fc and nulls at about fc +/- bw/2.

    The MA filter is applied ``order`` times, reversing the signal between stages, so the stages
    alternate forward and backward in time: the phase of each forward stage is canceled by the
    next backward stage (zero-phase for even orders), and every stage sharpens the band edges and
    lowers the sidelobes (the magnitude response is that of one MA stage raised to the power
    ``order``). MA stages are cheap and always stable (FIR), which makes the filter convenient
    for long multichannel recordings such as EEG or EMG.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    fc : float
        Center frequency of the bandpass filter, normalized by the sampling frequency (between 0
        and 0.5).
    bw : float
        Null-to-null bandwidth of the bandpass filter, normalized by the sampling frequency
        (between 0 and 1); the MA length is L = round(2/bw).
    order : int
        Number of MA stages (positive).

    Returns
    -------
    y : ndarray
        Filtered data, same shape as ``x``. Units of x.

    Notes
    -----
    - The filter runs forward and backward stages alternately: it has zero phase for even orders
      and the phase lag of a single MA stage, (L-1)/2 samples, for odd orders.
    - For fc < bw/2 the bands around +fc and -fc overlap and the gain near DC exceeds 1 (up to 2
      at fc = 0).
    - The filter edges are not padded: the first and last samples contain the transients of the
      MA stages (about L samples each).
    - See the alternative implementation bp_filter_complex_ma_alt.

    Examples
    --------
    Alpha-band EEG component centered at 10 Hz, with nulls at about 8 and 12 Hz (sampling
    frequency fs):

    >>> y = bp_filter_complex_ma(eeg, 10 / fs, 4 / fs, 4)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    N = x2.shape[1]
    # Lowpass MA prototype: first spectral zero at 1/L, about bw/2
    L = mround(2 / bw)
    h = np.ones(L) / L
    # Complex exponentials that shift the band around +fc (w) or -fc (v) to DC and back
    n = np.arange(N)
    w = np.exp(-1j * 2 * np.pi * fc * n)
    v = np.exp(1j * 2 * np.pi * fc * n)

    def stages(z):
        # MA cascade with a time reversal after each stage, so the stages alternate forward and
        # backward; an odd number of reversals is undone at the end
        for _ in range(order):
            z = lfilter(h, 1, z, axis=1)[:, ::-1]
        return z[:, ::-1] if order % 2 == 1 else z

    # Bands around +fc and -fc: shift to DC, lowpass, shift back; the two branches are conjugate
    # for a real x, so their sum is real
    y = np.real(stages(x2 * w) * v + stages(x2 * v) * w)
    return y.reshape(x.shape)
