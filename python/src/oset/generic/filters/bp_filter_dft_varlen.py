"""
bp_filter_dft_varlen - Bandpass filter using DFT filtering with a variable
number of DFT points.

Revision History:
    2008: First release
    2023: Debugged and renamed from deprecated version BPFilter2()
    2026: Python implementation
    2026: The spectrum is inverted at N points and the result cropped to the signal length (the
        inverse DFT at the signal length truncated or zero-padded the spectrum, so the output was
        not a filtered x); N smaller than the signal length is an error
    2026: fu <= 0 returns zeros of the shape of x (was (1, T) whatever the number of channels).
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and gave wrong values).
    2026 (v5.1.0): A negative fl is taken as 0 (the band starts at DC), as in MATLAB (the output
        was all zeros).

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters.bp_filter_dft import _dft_band


def bp_filter_dft_varlen(x, fl, fu, N):
    """Bandpass filter by zeroing N-point DFT bins outside [fl, fu].

    Ideal (brick-wall) bandpass filtering in the frequency domain: each channel is zero-padded to
    N samples, its N-point DFT is computed, the bins outside the band [fl, fu] (and their
    negative-frequency mirrors) are set to zero, and the inverse DFT is cropped to the signal
    length. Bin k (frequency k/N) is kept for floor(fl*N) <= k < ceil(fu*N). A larger N gives a
    finer frequency grid for the band edges and pushes the circular wrap-around of the filter's
    (non-causal, sinc-like) impulse response into the padded part. As for any brick-wall filter,
    sharp band edges cause ringing (Gibbs) around sharp transients of the signal. Same method as
    ``bp_filter_dft``, which uses N = signal length.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    fl, fu : float
        Lower and upper cut-off frequencies normalized by the sampling frequency (Hz / fs).
        A negative fl is taken as 0 (the band starts at DC).
    N : int
        Number of DFT points, at least the signal length ``x.shape[-1]``. The signal is
        zero-padded to N samples, filtered, and the first ``x.shape[-1]`` samples are returned.
        N smaller than the signal length raises ``ValueError`` (the DFT of a truncated record
        cannot filter the whole signal).

    Returns
    -------
    y : ndarray
        Filtered data, same shape as ``x``. Units of x.

    Notes
    -----
    The filter does not perform any windowing on the data. fu <= 0 returns zeros (same shape as
    ``x``).
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    T = x2.shape[1]
    if N < T:
        raise ValueError(f"N ({N}) must be at least the signal length ({T}): the DFT of a truncated "
                         "record cannot filter the whole signal")
    # Zero-padded spectrum with the bins outside [fl, fu] zeroed (None: empty passband)
    S = _dft_band(np.fft.fft(x2, N, axis=1), N, fl, fu)
    if S is None:
        return np.zeros_like(x)  # empty passband: all-zero output
    y = np.real(np.fft.ifft(S, N, axis=1))  # filtered zero-padded signal
    return y[:, :T].reshape(x.shape)  # cropped to the signal length
