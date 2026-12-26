"""
sqi_rank_spectral_energy - Channel ranking by the energy ratio in the 1-70 Hz band.

Most of the energy of the ECG lies between about 1 and 70 Hz, while baseline wander lies
below and muscle noise and high-frequency interference largely above. The index is the share
of the channel power (mean removed) in that band, computed from the discrete Fourier transform
of the record, and the channels are ranked by decreasing index; a channel whose index is
undefined (a constant channel, e.g. all zeros, or a channel containing a NaN sample) gets NaN
and is ranked last.

Revision History:
    2020: First release
    2026: Renamed from SQI4; Python implementation (0-based channel numbers)
    2026: Channels with a NaN index (e.g. an all-zero channel, 0/0) are ranked last (MATLAB sort
        'descend' ranked them first)
    2026 (v5.1.0): The band power share is computed from the DFT of the mean-removed channel. It
        was the output/input power ratio of a zero-phase Chebyshev type II bandpass of very high
        order, whose edge transients dominated the index (values above 1, e.g. 2 to 4 for a 10 Hz
        sine, depending on the record length). The index is now in [0, 1] and identical in MATLAB
        and Python; a vector is one channel; optional band (3rd input).

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port, DFT-based index

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def sqi_rank_spectral_energy(x, fs, band=None):
    """Rank channels by the decreasing share of their power in the 1-70 Hz band.

    With X[k] the discrete Fourier transform of a mean-removed channel of N samples, at the
    frequencies f[k] = k fs/N, the index is

        sum over band[0] <= |f[k]| <= band[1] of |X[k]|^2  /  sum over k of |X[k]|^2,

    where |f[k]| is the frequency folded to [0, fs/2]. By Parseval's relation this is the power
    of the band-limited channel over its total power, without the transients of a filter: it is
    between 0 and 1 and does not depend on the record length beyond the frequency resolution
    fs/N. The mean of each channel is removed first, so a constant offset does not count as
    out-of-band power.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples), in any amplitude unit (the index is a
        dimensionless power ratio); a vector is one channel (any orientation).
    fs : float
        Sampling frequency (Hz).
    band : array_like, optional
        Band edges [low, high] (Hz), both included, 0 <= low < high. The upper edge is in effect
        capped at fs/2 (when fs < 2 high the band extends to the Nyquist frequency).
        Default [1, 70] (the ECG band).

    Returns
    -------
    values : ndarray
        Index values of the channels (dimensionless, in [0, 1]), sorted (best first; NaN last).
        A constant channel (e.g. all zeros) and a channel containing a NaN sample have the
        index NaN.
    ranking : ndarray of int
        0-based channel numbers in the same order.
    """
    band = np.array([1.0, 70.0]) if band is None or np.size(band) == 0 else np.ravel(np.asarray(band, dtype=float))
    if not (band.size == 2 and band[0] >= 0 and band[1] > band[0]):
        raise ValueError("band must be [low, high] in Hz, with 0 <= low < high.")
    if not (np.ndim(fs) == 0 and fs > 0):
        raise ValueError("fs must be a positive scalar (Hz).")
    x = np.asarray(x, dtype=float)
    if x.ndim <= 1 or (x.ndim == 2 and 1 in x.shape):
        x = x.reshape(1, -1)  # a vector (row or column) is one channel
    N = x.shape[1]

    # A constant channel has no power once its mean is removed: its index is undefined (0/0)
    flat = np.max(x, axis=1) == np.min(x, axis=1)

    # Power spectrum of the mean-removed channels (the offset is not out-of-band power)
    P = np.abs(np.fft.fft(x - np.mean(x, axis=1, keepdims=True), axis=1)) ** 2

    # Frequencies of the DFT bins folded to [0, fs/2], so that the band holds its positive and
    # negative frequency bins
    f = np.arange(N) * fs / N
    f = np.minimum(f, fs - f)
    in_band = (f >= band[0]) & (f <= band[1])

    # Share of the channel power in the band (Parseval); at most 1 (rounding of the two sums)
    with np.errstate(invalid="ignore", divide="ignore"):
        ind = np.minimum(np.sum(P[:, in_band], axis=1) / np.sum(P, axis=1), 1.0)
    ind[flat] = np.nan

    # Decreasing index, ties in channel order; a NaN index (e.g. of a dead channel) is ranked last
    ranking = np.argsort(-ind, kind="stable")
    return ind[ranking], ranking
