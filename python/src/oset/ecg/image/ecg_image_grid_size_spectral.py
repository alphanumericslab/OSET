"""
ecg_image_grid_size_spectral - Candidate grid sizes of an ECG image from the average spectrum of its patches.

Revision History:
    2023: First release (ECG-Image-Kit)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the first output is the
        horizontal period and the second the vertical one (they were swapped); gray-level and
        RGB images are processed with the same polarity (they had opposite polarities);
        subpixel periods by parabolic interpolation of the spectral peaks; the edge detection
        option and the patches of variable size are dropped.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._ecg_image_common import flatten_background, local_peaks, random_patches


def _periods(spectrum_db, min_prominence):
    """Periods (pixels) of the peaks of a one-sided spectrum, by decreasing prominence."""

    # Frequencies up to 0.5 cycles/pixel
    half = spectrum_db[:spectrum_db.size // 2 + 1]
    peaks, prominences = local_peaks(half)
    keep = prominences >= min_prominence
    peaks = peaks[keep][np.argsort(-prominences[keep], kind="stable")]

    # Parabolic interpolation of the peak, for a resolution finer than one DFT bin
    a = half[peaks - 1]
    b = half[peaks]
    c = half[peaks + 1]
    curvature = a - 2 * b + c
    shift = np.zeros(peaks.size)
    ok = curvature < 0
    shift[ok] = 0.5 * (a[ok] - c[ok]) / curvature[ok]
    return spectrum_db.size / (peaks + shift)


def ecg_image_grid_size_spectral(img, num_tiles=5, num_patches=100, min_prominence=1.0, window_sigma=0.3,
                                 average="median", blur_fraction=0.1, k_sigma=0.7):
    """Candidate grid sizes of an ECG image from the average two-dimensional spectrum of its patches.

    A periodic grid gives spectral peaks at its repetition frequency and at the harmonics. The
    power spectra (two-dimensional DFT) of Gaussian-windowed random patches are averaged, so
    that the peaks of the grid, present in all the patches, remain, while the ECG traces and the
    text, which change from one patch to another, are attenuated. The average spectrum is
    reduced to its mean over each frequency axis, in dB, and the peaks of the two marginal
    spectra, refined by parabolic interpolation, give the candidate horizontal and vertical
    periods.

    Parameters
    ----------
    img : array_like, shape (rows, columns) or (rows, columns, 3)
        ECG image (gray levels or RGB, any numeric type), dark lines on a bright background,
        with the grid parallel to the image borders.
    num_tiles : int, optional
        The patches are 1/num_tiles of the image in each direction. Default 5.
    num_patches : int, optional
        Number of random patches. Default 100.
    min_prominence : float, optional
        Minimum prominence of a spectral peak in dB. Default 1.
    window_sigma : float or None, optional
        Standard deviation of the Gaussian window, as a fraction of the patch size in each
        direction; None or NaN: no window. Default 0.3.
    average : {'median', 'mean'}, optional
        Average of the spectra over the patches. Default 'median', robust to the patches with
        text or traces.
    blur_fraction : float or None, optional
        Standard deviation of the Gaussian blur that estimates the shadows of the page, as a
        fraction of the mean of the image height and width; None or NaN: no shadow removal. Default
        0.1.
    k_sigma : float or None, optional
        Soft saturation level of the density, in standard deviations; None or NaN: no saturation.
        Default 0.7.

    Returns
    -------
    periods_x : ndarray
        Candidate distances between the vertical grid lines in pixels (along the columns, the
        time axis), by decreasing prominence; empty if the spectrum has no peak.
    periods_y : ndarray
        Candidate distances between the horizontal grid lines in pixels (along the rows, the
        amplitude axis), by decreasing prominence.

    Raises
    ------
    ValueError
        For an image that is constant, not two-dimensional or too small for the patches, and
        an option out of range.

    Notes
    -----
    The patches are drawn from the random stream of OSET: seed it with
    ``oset.generic.random.rng`` for reproducible results (the same patches as MATLAB after the
    same seed). The candidates include the harmonics (integer fractions) of the coarse grid,
    one of which is the fine grid: identify them with the image resolution or
    ``ecg_image_grid_size_paper``. The frequency resolution is one cycle per patch, so periods
    longer than about a third of the patch are not resolved.

    References
    ----------
    Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA, Sameni R.
    ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep learning-based
    electrocardiogram digitization. Physiological Measurement, 2024; 45(5): 055019,
    doi:10.1088/1361-6579/ad4954.

    Examples
    --------
    >>> periods_x, periods_y = ecg_image_grid_size_spectral(img)  # doctest: +SKIP
    """
    if average not in ("median", "mean"):
        raise ValueError("average must be 'median' or 'mean'")
    if not min_prominence >= 0:
        raise ValueError("min_prominence must be nonnegative (dB)")
    if window_sigma is not None and np.isnan(window_sigma):
        window_sigma = None
    if window_sigma is not None and not window_sigma > 0:
        raise ValueError("window_sigma must be positive")
    ink = flatten_background(img, blur_fraction, k_sigma)
    spectra = []
    for patch in random_patches(ink, num_tiles, num_patches):
        # Remove the mean and taper the patch, against leakage over the grid peaks
        patch = patch - patch.mean()
        if window_sigma is not None:
            rows, cols = patch.shape
            w_rows = np.exp(-0.5 * ((np.arange(rows) - (rows - 1) / 2) / (window_sigma * rows)) ** 2)
            w_cols = np.exp(-0.5 * ((np.arange(cols) - (cols - 1) / 2) / (window_sigma * cols)) ** 2)
            patch = patch * np.outer(w_rows, w_cols)
        spectra.append(np.abs(np.fft.fft2(patch)) ** 2 / patch.size)

    # The grid is in all the patches, the traces and the text only in some
    spectrum = np.median(spectra, axis=0) if average == "median" else np.mean(spectra, axis=0)

    # Marginal spectra (dB) along the horizontal and vertical frequencies
    tiny = np.finfo(float).tiny
    spectrum_x = 10 * np.log10(spectrum.mean(axis=0) + tiny)
    spectrum_y = 10 * np.log10(spectrum.mean(axis=1) + tiny)
    return _periods(spectrum_x, min_prominence), _periods(spectrum_y, min_prominence)
