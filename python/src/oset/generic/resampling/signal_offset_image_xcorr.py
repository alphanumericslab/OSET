"""
signal_offset_image_xcorr - Time and amplitude offsets of a signal relative to a reference, by matching waveform images.

Revision History:
    2024: First release (MATLAB script for the comparison of digitized ECG images with their signals)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: missing samples are NaN (they
        were zeros, which were matched as part of the signal); the two signals can have
        different lengths; equal maxima of the correlation are resolved by the smallest offsets.
    2026 (v5.1.1): amp_range also applies to the mean offset; a signal without a sample inside
        it is an error; the default range is that of the finite samples.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import imgaussfilt


def signal_offset_image_xcorr(x_ref, x, num_levels=512, sigma=0.5, amp_range=None):
    """Time and amplitude offsets of a signal relative to a reference, by matching their waveform images.

    Each signal is drawn as a binary image (amplitude level x sample: one pixel per sample, at
    the level of its amplitude), slightly blurred, and the two offsets are the lags of the
    maximum of the two-dimensional cross-correlation of the images. Every sample votes for an
    offset, so missing segments, dropouts and outliers remove votes without biasing the
    estimate, unlike the difference of the means or a one-dimensional cross-correlation of
    signals with unknown offsets. It is used to compare digitized or reconstructed signals with
    the original.

    Parameters
    ----------
    x_ref : array_like
        Reference signal, a vector in any orientation; NaN where missing.
    x : array_like
        Signal, a vector in any orientation and of any length, at the sampling frequency and in
        the unit of ``x_ref``; NaN where missing. Mark the dropouts as NaN: a run of a constant
        value is matched as part of the signal.
    num_levels : int, optional
        Number of amplitude levels of the images, at least 2. Default 512. The resolution of
        ``amp_offset`` is the amplitude range divided by ``num_levels`` - 1.
    sigma : float, optional
        Standard deviation of the Gaussian blur of the images, in pixels (samples and levels):
        the tolerance of the match to noise. Default 0.5; 0: no blur.
    amp_range : (float, float), optional
        Amplitude range [min, max] of the levels, in the unit of the signals; the samples
        outside it are ignored in the three outputs. Default (None): the range of the finite
        samples of both signals.

    Returns
    -------
    time_offset : int
        Delay of ``x`` relative to ``x_ref`` in samples: ``x[n + time_offset]`` matches
        ``x_ref[n]``.
    amp_offset : float
        Amplitude of ``x`` minus that of ``x_ref`` (unit of the signals), from the
        cross-correlation, a multiple of the level spacing.
    amp_offset_mean : float
        The same offset as the mean difference of the overlapping samples after the time
        alignment, over the pairs whose two samples are inside the amplitude range: not
        quantized, but sensitive to the outliers inside the range. NaN without such a pair.

    Raises
    ------
    ValueError
        For inputs that are not vectors, a signal without a valid sample or without a sample
        inside ``amp_range``, an empty amplitude range, and an option out of range.

    Notes
    -----
    The images have ``num_levels`` rows and one column per sample, and the correlation is
    computed with two-dimensional FFTs of (2 ``num_levels`` - 1) x (samples of ``x`` + samples
    of ``x_ref`` - 1) points: reduce ``num_levels`` or cut long signals into segments to limit
    the memory. When several offsets give the same largest correlation (within a relative
    tolerance of 1e-9), the one with the smallest time offset, then the smallest amplitude
    offset, is returned.

    Examples
    --------
    >>> import numpy as np
    >>> x_ref = np.sin(2 * np.pi * np.arange(200) ** 2 / 8000)  # rising frequency: one alignment
    >>> time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(x_ref, x_ref[30:] + 0.5)
    >>> time_offset, round(amp_offset, 2), round(amp_offset_mean, 6)
    (-30, 0.5, 0.5)
    """
    x_ref = np.asarray(x_ref, dtype=float)
    x = np.asarray(x, dtype=float)
    if x_ref.ndim > 2 or x_ref.size != max(x_ref.shape, default=0) or x.ndim > 2 or x.size != max(x.shape, default=0):
        raise ValueError("x_ref and x must be vectors")
    x_ref = x_ref.ravel()
    x = x.ravel()
    if num_levels != int(num_levels) or num_levels < 2:
        raise ValueError("num_levels must be an integer of at least 2")
    num_levels = int(num_levels)
    if not sigma >= 0:
        raise ValueError("sigma must be nonnegative (pixels)")
    if not (np.any(np.isfinite(x_ref)) and np.any(np.isfinite(x))):
        raise ValueError("x_ref and x must each have a valid sample")
    if amp_range is None:
        finite = np.concatenate([x_ref[np.isfinite(x_ref)], x[np.isfinite(x)]])
        lo, hi = finite.min(), finite.max()
    else:
        if np.size(amp_range) != 2:
            raise ValueError("amp_range must be [min, max]")
        lo, hi = float(amp_range[0]), float(amp_range[1])
    if not hi > lo:
        raise ValueError("the amplitude range is empty")
    step = (hi - lo) / (num_levels - 1)

    # Samples used by the images and by the mean difference: inside the range, not NaN
    with np.errstate(invalid="ignore"):
        in_ref = (x_ref >= lo) & (x_ref <= hi)
        in_x = (x >= lo) & (x <= hi)
    if not (in_ref.any() and in_x.any()):
        raise ValueError("x_ref and x must each have a sample inside amp_range")

    def image(v, used):
        out = np.zeros((num_levels, v.size))
        n = np.flatnonzero(used)  # the other samples leave an empty column
        out[np.floor((v[n] - lo) / step + 0.5).astype(int), n] = 1
        return imgaussfilt(out, sigma) if sigma > 0 else out

    # Joint search of the time and amplitude shifts: two-dimensional cross-correlation of the
    # images, by FFT; entry (i, j) is the lag i (levels) and j (samples), negative lags wrapped
    rows = 2 * num_levels - 1
    cols = x.size + x_ref.size - 1
    c = np.real(np.fft.ifft2(np.fft.fft2(image(x, in_x), s=(rows, cols))
                             * np.conj(np.fft.fft2(image(x_ref, in_ref), s=(rows, cols)))))
    i, j = np.nonzero(c >= c.max() * (1 - 1e-9))
    level_lag = np.where(i >= num_levels, i - rows, i)
    lag = np.where(j >= x.size, j - cols, j)

    # Equal maxima (rounding errors of the FFT included): the smallest time, then amplitude, offset
    best = np.lexsort((level_lag, lag, np.abs(level_lag), np.abs(lag)))[0]
    lag = int(lag[best])
    amp_offset = float(level_lag[best] * step)

    # Amplitude offset without quantization, over the aligned samples
    n = np.arange(max(0, -lag), min(x_ref.size, x.size - lag))
    n = n[in_x[n + lag] & in_ref[n]]
    diff = x[n + lag] - x_ref[n]
    return lag, amp_offset, float(diff.mean()) if diff.size else float("nan")
