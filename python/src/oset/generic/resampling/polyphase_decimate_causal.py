"""
polyphase_decimate_causal - Causal polyphase FIR decimator with continuous block boundaries.

Revision History:
    2025: First release (Python)
    2026: Single exact vectorized implementation (replaces the loop version and the
          "optimized" variant of 2025) and MATLAB version
    2026 (v5.1.0): Help: the two conditions of block-wise processing that matches one-pass
        decimation are stated together.

Authors:
    Reza Sameni, 2025

References:
    Vaidyanathan, P. P. (1993). Multirate Systems and Filter Banks. Prentice Hall.
    Crochiere, R. E., & Rabiner, L. R. (1983). Multirate Digital Signal Processing.
    Prentice Hall.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def polyphase_decimate_causal(in_sig, dec_filter_h, dec_rate, init_cond=None):
    """Causal polyphase FIR decimator with continuous block boundaries.

    Filters a signal block with a causal FIR anti-aliasing filter h of length L and keeps
    every M-th output sample, without computing the discarded samples: h is split into its M
    polyphase branches ``e_m[k] = h[k*M + m]``, m = 0, ..., M-1, each branch filters the
    input subsequence that feeds it at the low rate, and the branch outputs are summed (the
    decimator noble identity). This costs about L/M multiplications per input sample instead
    of L. The last L-1 input samples are returned as the state of the filter, so that a long
    recording streamed block by block (e.g. real-time ECG acquisition) is decimated exactly
    as if it were processed in one piece, under the two conditions stated below.

    On the buffer ``x = [init_cond, in_sig]`` (0-based) the output samples are
    ``y[n] = sum_{k=0..L-1} h[k] * x[L-1 + n*M - k]``, n = 0, 1, ..., i.e. the full-rate
    causal convolution of the input with h, whose first output aligns with the first sample
    of ``in_sig``, kept at every M-th sample. With a zero initial state this equals
    ``scipy.signal.lfilter(h, 1, in_sig)[::M]``. To match one-pass decimation when a signal is
    processed in blocks, use block lengths divisible by ``dec_rate`` (every block then starts on
    the decimation grid) and pass the ``final_cond`` of each block as the ``init_cond`` of the
    next block.

    Parameters
    ----------
    in_sig : array_like
        Input signal block (vector, any orientation).
    dec_filter_h : array_like
        FIR decimation (lowpass) filter impulse response (length L), e.g. with a cutoff below
        fs / (2 M).
    dec_rate : int
        Decimation factor M (positive integer).
    init_cond : array_like, optional
        The previous block's last L-1 input samples (``final_cond`` of the previous call).
        Default (None or empty): zeros, a filter at rest.

    Returns
    -------
    in_sig_decimated : ndarray
        Decimated output block, ``ceil(len(in_sig) / M)`` samples (1-D).
    final_cond : ndarray
        The last L-1 samples of the buffer, to be used as ``init_cond`` of the next block.

    Raises
    ------
    ValueError
        If ``dec_rate`` is not a positive integer or ``init_cond`` does not have L-1 samples.
        An empty filter returns two empty arrays.

    Examples
    --------
    Decimate a 1 kHz signal by 4 in blocks of 400 samples; the result equals one-piece
    filtering:

    >>> from scipy.signal import firwin, lfilter
    >>> h = firwin(65, 0.8 / 4)             # anti-aliasing lowpass, L = 65
    >>> ecg = np.random.randn(4000)
    >>> zi, y = None, []
    >>> for k in range(0, len(ecg), 400):
    ...     yk, zi = polyphase_decimate_causal(ecg[k:k + 400], h, 4, zi)
    ...     y.append(yk)
    >>> bool(np.allclose(np.concatenate(y), lfilter(h, 1, ecg)[::4]))
    True
    """
    x_in = np.asarray(in_sig, dtype=float).ravel()
    h = np.asarray(dec_filter_h, dtype=float).ravel()
    M = int(dec_rate)
    if M <= 0 or M != dec_rate:
        raise ValueError("dec_rate must be a positive integer")
    L = h.size
    if L == 0:
        return np.array([]), np.array([])
    mem = L - 1  # filter memory: samples carried from one block to the next
    if init_cond is None or np.size(init_cond) == 0:
        z = np.zeros(mem)
    else:
        z = np.asarray(init_cond, dtype=float).ravel()
        if z.size != mem:
            raise ValueError("init_cond must have length len(dec_filter_h)-1")
    # Buffer: the carried state followed by the new block
    x = np.concatenate([z, x_in])
    N = x.size
    final_cond = x[N - mem:].copy()
    # Number of full-length output positions L-1, L-1+M, ... inside the buffer
    num_out = (N - L) // M + 1
    if num_out <= 0:
        return np.array([]), final_cond
    # Sum of the polyphase branches: branch m uses the taps h[m], h[m+M], ... and the input
    # samples M apart that they multiply, so it runs entirely at the low rate
    y = np.zeros(num_out)
    for m in range(min(M, L)):
        e = h[m::M]                      # polyphase branch m
        K = e.size
        start = L - 1 - m - (K - 1) * M  # first input sample feeding branch m
        v = x[start + M * np.arange(num_out + K - 1)]  # low-rate input of branch m
        y += np.convolve(v, e, mode="valid")
    return y, final_cond
