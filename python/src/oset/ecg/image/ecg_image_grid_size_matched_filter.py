"""
ecg_image_grid_size_matched_filter - Candidate grid sizes of an ECG image from matched filters shaped as a grid square.

Revision History:
    2023: First release (ECG-Image-Kit)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: no figure is opened (one was
        always opened); gray-level and RGB images are processed with the same polarity (they
        had opposite polarities); the same masks, computed as differences of box sums.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._ecg_image_common import flatten_background, local_peaks, random_patches


def _box_sum(z, size):
    """Sum of z over size x size squares that start size // 2 pixels before each pixel (zero outside z)."""
    rows, cols = z.shape
    c = np.zeros((rows + 1, cols + 1))
    c[1:, 1:] = np.cumsum(np.cumsum(z, axis=0), axis=1)  # c[i, j]: sum of z[:i, :j]
    half = size // 2
    r0 = np.clip(np.arange(rows) - half, 0, rows)
    r1 = np.clip(np.arange(rows) - half + size, 0, rows)
    c0 = np.clip(np.arange(cols) - half, 0, cols)
    c1 = np.clip(np.arange(cols) - half + size, 0, cols)
    return c[np.ix_(r1, c1)] - c[np.ix_(r0, c1)] - c[np.ix_(r1, c0)] + c[np.ix_(r0, c0)]


def ecg_image_grid_size_matched_filter(img, min_size=2, max_size=30, num_tiles=4, num_patches=16,
                                       power_prctile=95.0, blur_fraction=0.1, k_sigma=0.7):
    """Candidate grid sizes of an ECG image from matched filters shaped as a grid square.

    The ink density of random patches is filtered by zero-mean masks, each the contour of a
    square of a given size. The output power is large where the contour falls on the grid
    lines, so the mean power of the strongest responses, as a function of the size, has local
    maxima at the grid period and at its multiples. The contour is computed as the difference
    of two box sums (a square minus the square inside it), which makes the cost independent of
    the size.

    Parameters
    ----------
    img : array_like, shape (rows, columns) or (rows, columns, 3)
        ECG image (gray levels or RGB, any numeric type), dark lines on a bright background,
        with a square grid parallel to the image borders.
    min_size, max_size : int, optional
        Smallest and largest grid sizes tested, in pixels (2 <= min_size < max_size). Defaults 2
        and 30.
    num_tiles : int, optional
        The patches are 1/num_tiles of the image in each direction. Default 4.
    num_patches : int, optional
        Number of random patches. Default 16.
    power_prctile : float, optional
        Percentile of the output power of a patch above which the power is averaged, 0 to 100.
        Default 95 (the strongest 5 % of the responses).
    blur_fraction : float or None, optional
        Standard deviation of the Gaussian blur that estimates the shadows of the page, as a
        fraction of the mean of the image height and width; None or NaN: no shadow removal. Default
        0.1.
    k_sigma : float or None, optional
        Soft saturation level of the density, in standard deviations; None or NaN: no saturation.
        Default 0.7.

    Returns
    -------
    grid_sizes : ndarray
        Candidate grid sizes in pixels (integers), by decreasing prominence; empty if the power
        has no local maximum.
    prominences : ndarray
        Their prominences in dB.
    sizes : ndarray
        All the sizes tested, in pixels.
    power : ndarray
        Mean output power at these sizes, in dB (relative to the unit-variance patches).

    Raises
    ------
    ValueError
        For an image that is constant, not two-dimensional or too small for the patches, and
        an option out of range.

    Notes
    -----
    The patches are drawn from the random stream of OSET: seed it with
    ``oset.generic.random.rng`` for reproducible results (the same patches as MATLAB after the
    same seed). The sizes are integers, the same in both directions; for a subpixel estimate of
    each direction use ``ecg_image_grid_size_spectral``. The candidates include the multiples of
    the grid period.

    References
    ----------
    Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA, Sameni R.
    ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep learning-based
    electrocardiogram digitization. Physiological Measurement, 2024; 45(5): 055019,
    doi:10.1088/1361-6579/ad4954.

    Examples
    --------
    >>> grid_sizes, prominences, sizes, power = ecg_image_grid_size_matched_filter(img)  # doctest: +SKIP
    """
    if min_size != int(min_size) or max_size != int(max_size) or not 2 <= min_size < max_size:
        raise ValueError("min_size and max_size must be integers with 2 <= min_size < max_size")
    if not 0 <= power_prctile <= 100:
        raise ValueError("power_prctile must be between 0 and 100")
    sizes = np.arange(int(min_size), int(max_size) + 1)
    ink = flatten_background(img, blur_fraction, k_sigma)
    power = []
    for patch in random_patches(ink, num_tiles, num_patches):
        sd = patch.std()
        if sd == 0:
            continue  # blank patch

        # Unit variance patches, so that they have equal weights in the average
        z = (patch - patch.mean()) / sd
        row = []
        for size in sizes + 1:  # opposite sides at a distance of size - 1 pixels
            # Contour of the square = full square minus the inner one, made zero-mean
            full = _box_sum(z, size)
            inner = _box_sum(z, size - 2)
            p = ((full - inner) / (4 * size - 4) - full / size ** 2) ** 2
            strongest = p[p >= np.percentile(p, power_prctile)].mean()
            row.append(10 * np.log10(strongest + np.finfo(float).tiny))
        power.append(row)
    if not power:
        raise ValueError("img has no patch with a grid")
    power = np.mean(np.array(power), axis=0)

    # Local maxima over the sizes: the grid period and its multiples
    peaks, prominences = local_peaks(power)
    order = np.argsort(-prominences, kind="stable")
    return sizes[peaks[order]].astype(float), prominences[order], sizes.astype(float), power
