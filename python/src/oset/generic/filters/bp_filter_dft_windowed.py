"""
bp_filter_dft_windowed - Zero-phase bandpass filtering by a windowed DFT mask.

Revision History:
    2010: First release
    2023: Debugged and renamed from deprecated version BPFilter3()
    2026: Python implementation, with the band bins corrected as in MATLAB (bin k indexed as its
        bin number, mirrored only for 1 <= k < N/2, bins kept from DC to Nyquist)
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and returned unchanged).

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import window


def bp_filter_dft_windowed(x, fc, bw, wname):
    """Zero-phase bandpass filtering by a windowed DFT mask.

    The N-point DFT of each channel is computed, the bins k (frequency k/N of the sampling
    frequency) between floor((fc - bw/2) N) and ceil((fc + bw/2) N), limited to DC ... Nyquist
    (0 <= k <= N // 2), are weighted by a window of the same length (the magnitude response over
    the band is the window shape: 'rectwin' gives a flat band with sharp edges and more
    time-domain ringing, tapered windows give a smooth band with less ringing), the same weights
    are applied to their negative-frequency mirrors N - k (so that the output is real), all other
    bins are set to zero, and the inverse DFT is taken. The filter is non-causal and has zero
    phase; as any DFT-domain filter it is circular, so the two ends of the record interact
    (detrend or taper the record if its ends differ much). A band clipped at DC or Nyquist gets a
    window of the remaining length.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    fc : float
        Center frequency, normalized by the sampling frequency.
    bw : float
        Bandwidth, normalized by the sampling frequency.
    wname : str or callable
        Window name as in MATLAB's ``window`` ('hamming', 'hann', 'hanning',
        'blackman', 'rectwin', 'bartlett', 'triang') or a function of the length.

    Returns
    -------
    y : ndarray
        Filtered data (real), same shape as ``x``. Units of x.

    Examples
    --------
    8 to 12 Hz (alpha band) of an EEG channel sampled at fs = 250 Hz, with a Hann-shaped band:

    >>> y = bp_filter_dft_windowed(eeg, 10 / 250, 4 / 250, "hann")  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    N = x2.shape[1]  # number of samples (DFT length)
    S = np.fft.fft(x2, N, axis=1)
    k = np.arange(int(np.floor((fc - bw / 2) * N)), int(np.ceil((fc + bw / 2) * N)) + 1)
    k = k[(k >= 0) & (k <= N // 2)]  # DFT bin numbers (frequency k/N), DC to Nyquist
    # Window over the bins of the band (the shape of the passband).
    w = window(wname, len(k))
    # Masked DFT: windowed band bins, their negative-frequency mirrors, zeros elsewhere.
    S1 = np.zeros_like(S)
    S1[:, k] = w * S[:, k]  # bin k is at index k (0-based); MATLAB index k + 1
    mirror = (k >= 1) & (2 * k != N)  # bins with a distinct negative-frequency bin N - k
    S1[:, N - k[mirror]] = w[mirror] * S[:, N - k[mirror]]
    # real() removes the rounding residue of the symmetric spectrum.
    return np.real(np.fft.ifft(S1, N, axis=1)).reshape(x.shape)
