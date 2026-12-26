"""
instantaneous_signal_params - Sliding-window amplitude, spectral moments, skewness and
kurtosis of a signal (causal or non-causal).

Revision History:
    2015: First release
    2020: Added help
    2023: Renamed from deprecated version InstParams()
    2024: Added A_hilbert output
    2026: Python implementation
    2026: Real cube root of the frequency skewness in the non-causal mode too (it was
        complex for negative third moments); frequency axis fs*(0:half-1)/nfft, the DFT
        bin frequencies (it was (fs/2)*(0:half-1)/half, right only for even window
        lengths); a flag other than 0 or 1 is an error (it returned zeros)
    2026 (v5.1.0): A one-sample signal returns f_hilbert = NaN (one value, as the other outputs):
        the phase derivative needs two samples (the output was empty; an error in MATLAB)

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import hilbert
from scipy.stats import kurtosis, skew

from oset._compat import mround


def instantaneous_signal_params(signal, fs, wlen, window, th, flag=None):
    """Sliding-window amplitude, spectral moments, skewness and kurtosis of a signal (causal or non-causal).

    A short window slides over the signal one sample at a time. Each segment is
    multiplied by the taper window and summarized by:

    - its RMS amplitude ``A``;
    - the moments of its normalized energy spectrum: with ``P(k) = |X(k)|^2`` on the DFT
      bins ``f_k = k * fs / wlen``, ``k = 0, ..., round(wlen / 2) - 1``, and the energy
      density ``P(k) / mean(P)``, the mean frequency (spectral centroid)
      ``f0 = sum(f_k P(k)) / sum(P)``, the bandwidth ``bw`` (square root of the second
      central moment) and the frequency skewness ``fskew`` (real cube root of the third
      central moment), all in Hz;
    - the time-domain skewness and kurtosis of the windowed samples.

    The frequency-domain features are computed only where ``A > th``, to avoid noisy
    estimates where the signal is too weak. In causal mode the value at sample ``i`` uses
    the ``wlen`` samples ending at ``i`` (usable online); in non-causal mode the window
    is centered on ``i``. In addition, the Hilbert-transform (analytic signal) envelope and
    instantaneous frequency of the whole signal are returned for comparison. Typical use:
    tracking the dominant frequency and bandwidth of acoustic or vibrational biosignals
    (e.g. heart or lung sounds) and of EMG-like bursts.

    Parameters
    ----------
    signal : array_like
        Input signal (vector, any orientation; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    wlen : int
        Sliding window length (samples).
    window : array_like
        Taper window of length ``wlen`` applied to each segment before the parameter
        calculation (vector, any orientation), e.g. ``np.hamming(wlen)`` or
        ``np.ones(wlen)``.
    th : float
        Amplitude threshold on ``A`` (same units as ``signal``); the frequency-domain
        features are computed only where ``A > th``. Set to 0 to compute them for every
        non-zero segment.
    flag : int, optional
        0: causal (default); 1: non-causal. Any other value raises ``ValueError``.

    Returns
    -------
    A : ndarray
        Instantaneous amplitude: RMS value of the windowed signal segment (the quantity
        compared with ``th``; units of ``signal``).
    f0 : ndarray
        Instantaneous (mean) frequency in Hz, the energy-density weighted mean of the DFT
        bin frequencies of each window.
    bw : ndarray
        Instantaneous bandwidth in Hz (energy-density weighted standard deviation of the
        frequency).
    fskew : ndarray
        Instantaneous frequency skewness in Hz (real cube root of the energy-density
        weighted third central moment of the frequency).
    skew : ndarray
        Instantaneous time-domain skewness of the windowed signal segment (dimensionless).
    kurt : ndarray
        Instantaneous time-domain kurtosis of the windowed signal segment (dimensionless; 3 for
        a Gaussian).
    f_hilbert : ndarray
        Instantaneous frequency (Hz) from the unwrapped phase of the analytic signal (the
        first sample repeats the second; NaN for a one-sample signal, which has no phase
        derivative).
    A_hilbert : ndarray
        Instantaneous amplitude (envelope) of the analytic signal (units of ``signal``).

    All outputs are 1-D arrays of length ``len(signal)`` (also for one sample or an empty
    signal).

    Notes
    -----
    Samples without a full window (the first ``wlen - 1`` samples in causal mode, the
    first ``ceil(wlen / 2) - 1`` and last ``wlen // 2`` in non-causal mode) keep
    ``A = f0 = bw = fskew = skew = 0`` and ``kurt = 3``; ``f0``, ``bw`` and ``fskew`` are
    also 0 where ``A <= th``.

    In non-causal mode the segment of the (0-based) sample ``i`` is
    ``i - ceil(wlen / 2) + 1, ..., i + wlen // 2``, so for even ``wlen`` the window
    center is half a sample after ``i``.

    ``skew`` and ``kurt`` are the biased (maximum-likelihood) estimates, as MATLAB
    ``skewness`` and ``kurtosis`` with their default flag; the kurtosis is not the excess
    kurtosis.

    The frequency resolution is ``fs / wlen``; the frequency moments use the bins below
    ``fs / 2`` (the Nyquist bin of an even window is excluded).
    """
    flag = 0 if flag is None else flag
    if np.size(flag) != 1 or not (flag == 0 or flag == 1):
        raise ValueError("flag must be 0 (causal) or 1 (non-causal)")
    s = np.asarray(signal, dtype=float).ravel()
    window = np.asarray(window, dtype=float).ravel()
    N = len(s)
    A, f0, bw = np.zeros(N), np.zeros(N), np.zeros(N)
    fskew = np.zeros(N)
    sk, kt = np.zeros(N), np.zeros(N) + 3  # kurtosis 3 (Gaussian) where no full window is available
    # Analytic signal of the whole record: envelope and instantaneous frequency from the phase
    # derivative (the first difference is repeated to keep the signal length)
    h = hilbert(s)
    A_hilbert = np.abs(h)
    fh = fs * np.diff(np.unwrap(np.angle(h))) / (2 * np.pi)
    # one sample has no phase derivative: NaN, so that every output has the signal length
    f_hilbert = np.concatenate([fh[:1], fh]) if N != 1 else np.full(1, np.nan)
    # Causal: the window ends at sample i (past samples only)
    if flag == 0:
        centers = range(wlen - 1, N)
        lo_off, hi_off = wlen - 1, 0
    # Non-causal: the window is centered on sample i (half a sample later for even wlen)
    elif flag == 1:
        centers = range(int(np.ceil(wlen / 2)) - 1, N - wlen // 2)
        lo_off, hi_off = int(np.ceil(wlen / 2)) - 1, wlen // 2
    for i in centers:
        x = window * s[i - lo_off:i + hi_off + 1]
        # Energy spectrum on the bins below fs/2, normalized to a unit-mean density so that
        # mean(f * dens) is the energy-weighted mean frequency
        nfft = len(x)
        half = mround(nfft / 2)
        XX = np.abs(np.fft.fft(x, nfft)[:half]) ** 2
        dens = XX / np.mean(XX)
        f = fs * np.arange(half) / nfft  # DFT bin frequencies
        # Time-domain features of the windowed segment (biased estimates, as MATLAB)
        A[i] = np.sqrt(np.mean(np.abs(x) ** 2))
        with np.errstate(invalid="ignore", divide="ignore"):
            sk[i] = skew(x, bias=True)
            kt[i] = kurtosis(x, fisher=False, bias=True)
        # Compute the spectral moments only when the RMS amplitude of the windowed segment exceeds th
        if A[i] > th:
            f0[i] = np.mean(f * dens)
            bw[i] = np.sqrt(np.mean((f - f0[i]) ** 2 * dens))
            m3 = np.mean((f - f0[i]) ** 3 * dens)
            fskew[i] = np.cbrt(m3)  # real cube root keeps the sign of the third moment
    return A, f0, bw, fskew, sk, kt, f_hilbert, A_hilbert
