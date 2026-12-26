"""
bp_filter_dft - Bandpass filter by zeroing the DFT bins outside a frequency band.

Revision History:
    2008: First release.
    2023: Debugged and renamed from deprecated version BPFilter.
    2026: Python port.
    2026: fu <= 0 returns zeros of the shape of x (was (1, N) whatever the number of channels).
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and returned unchanged).
    2026 (v5.1.0): A negative fl is taken as 0 (the band starts at DC), as in MATLAB (the
        negative bin index zeroed the whole spectrum and the output was all zeros); also in
        bp_filter_dft_varlen, which shares the band selection.

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _dft_band(S, N, fl, fu):
    """Zero, in place, the DFT bins of S (channels x N) outside the band [fl, fu].

    Keeps the bins k = floor(fl*N), ..., ceil(fu*N) - 1 and their negative-frequency mirrors
    N - k, so the inverse DFT stays real. A negative fl is taken as 0 (no bin below DC).
    Returns None when ceil(fu*N) <= 0 (empty band; the caller returns zeros of the shape of
    its input).
    """
    # Remove the bins below fl and their mirrors (none for fl <= 0: a negative index would
    # count from the end of the spectrum)
    k_low = max(int(np.floor(fl * N)), 0)
    S[:, :k_low] = 0
    S[:, N - k_low + 1:N] = 0
    # Remove the bins from fu up to Nyquist and their mirrors (k = k_high, ..., N - k_high)
    k_high = int(np.ceil(fu * N))
    if k_high <= 0:
        return None
    S[:, k_high:N - k_high + 1] = 0
    return S


def bp_filter_dft(x, fl, fu):
    """Bandpass filter by zeroing the DFT bins outside a frequency band.

    Computes the DFT of each channel over the whole record, sets to zero the bins outside the
    band [fl, fu] (and their mirror negative-frequency bins, so the output stays real) and
    returns the inverse DFT. With N samples the kept bins are k = floor(fl*N), ...,
    ceil(fu*N) - 1 and their mirrors N - k. This is an ideal (brick-wall) filter on the DFT
    grid: it has zero phase and no transition band, but since no window is applied it assumes
    the record is periodic, so the discontinuity between the last and first samples and any
    strong out-of-band component near the band edges leak as ringing (Gibbs oscillations) over
    the whole record. It suits offline filtering of records whose band of interest is well
    separated from the rejected components.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    fl : float
        Lower cut-off frequency, normalized by the sampling frequency (fl <= fu, at most 0.5;
        fl = 0 keeps DC; a negative fl is taken as 0).
    fu : float
        Upper cut-off frequency, normalized by the sampling frequency (at most 0.5).

    Returns
    -------
    y : ndarray
        Filtered data, same shape as ``x``. Units of x.

    Notes
    -----
    - The band is half-open on the DFT grid: the bin at fl*N is kept and the bin at fu*N is
      removed when these are integers (fl = fu gives a zero output when fl*N is an integer, and
      keeps the single bin floor(fl*N) otherwise).
    - fu <= 0 returns zeros (same shape as ``x``).
    - The filter does not perform any windowing on the data.

    Examples
    --------
    0.5-40 Hz ECG band at the sampling frequency fs:

    >>> y = bp_filter_dft(ecg, 0.5 / fs, 40 / fs)  # doctest: +SKIP
    """
    if fl > 0.5:
        raise ValueError("fl may not exceed 0.5")
    if fu > 0.5:
        raise ValueError("fu may not exceed 0.5")
    if fl > fu:
        raise ValueError("fl may not exceed fu")
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    N = x2.shape[1]
    S = _dft_band(np.fft.fft(x2, N, axis=1), N, fl, fu)
    if S is None:  # empty band: all-zero output
        return np.zeros_like(x)
    return np.real(np.fft.ifft(S, N, axis=1)).reshape(x.shape)
