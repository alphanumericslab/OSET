"""
_ecg_image_common - Shared parts of the ECG image functions: ink density, background, random patches and
peaks of a profile. Not part of the public API.

Revision History:
    2023: First release (inside the grid estimation functions of ECG-Image-Kit)
    2026 (v5.1.0): First version in OSET, in MATLAB (private functions of matlab/tools/ecg/image) and Python.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import imgaussfilt, randi
from oset.generic.filters.saturation_tanh import saturation_tanh


def ink_density(img, dark_foreground=True):
    """Gray-level image in [0, 1] in which the foreground (ink) is bright.

    Parameters
    ----------
    img : array_like, shape (rows, columns) or (rows, columns, 3 or 4)
        Gray-level or RGB(A) image, of any numeric type (the alpha channel is ignored).
    dark_foreground : bool, optional
        True (default) for dark ink on a bright background.

    Returns
    -------
    ink : ndarray, shape (rows, columns)
        1 at the darkest (dark_foreground) or brightest pixel of the image, 0 at the opposite.
    """
    x = np.asarray(img, dtype=float)
    if x.ndim == 3 and x.shape[2] in (3, 4):
        x = 0.2989 * x[:, :, 0] + 0.5870 * x[:, :, 1] + 0.1140 * x[:, :, 2]  # ITU-R BT.601 luma
    if x.ndim != 2 or x.size == 0:
        raise ValueError("img must be a gray-level or RGB(A) image")
    if not np.all(np.isfinite(x)):
        raise ValueError("img must not contain NaN or infinite values")
    span = np.ptp(x)
    if span == 0:
        raise ValueError("img is constant")

    # Full gray scale, whatever the bit depth
    x = (x - x.min()) / span
    return 1 - x if dark_foreground else x


def flatten_background(img, blur_fraction, k_sigma):
    """Ink density without the shadows, softly saturated so that the traces do not dominate the grid.

    Parameters
    ----------
    img : array_like
        ECG image, dark lines on a bright background.
    blur_fraction : float or None
        Standard deviation of the Gaussian blur that estimates the background, as a fraction of
        the mean of the image height and width. None or NaN: no shadow removal.
    k_sigma : float or None
        Saturation level, in standard deviations of the density. None or NaN: no saturation.

    Returns
    -------
    ink : ndarray, shape (rows, columns)
    """
    ink = ink_density(img)
    if blur_fraction is not None and not np.isnan(blur_fraction):
        if not blur_fraction > 0:
            raise ValueError("blur_fraction must be positive")
        paper = 1 - ink
        background = imgaussfilt(paper, blur_fraction * np.mean(paper.shape))
        paper = paper / np.maximum(background, np.finfo(float).eps)  # illumination is multiplicative
        ink = (paper.max() - paper) / np.ptp(paper)
    if k_sigma is not None and not np.isnan(k_sigma):
        if not k_sigma > 0:
            raise ValueError("k_sigma must be positive")
        ink = np.reshape(saturation_tanh((ink - ink.mean()).reshape(1, -1), k_sigma, "ksigma"), ink.shape)
    return ink


def random_patches(ink, num_tiles, num_patches):
    """Patches of 1/num_tiles of the image height and width, at uniformly random positions.

    The positions are drawn from the random stream of OSET (oset.generic.random.rng), row then
    column for each patch, as MATLAB's randi does after the same seed.
    """
    if num_tiles < 1 or num_tiles != int(num_tiles) or num_patches < 1 or num_patches != int(num_patches):
        raise ValueError("num_tiles and num_patches must be positive integers")
    rows = ink.shape[0] // int(num_tiles)
    cols = ink.shape[1] // int(num_tiles)
    if min(rows, cols) < 8:
        raise ValueError("the image is too small for this number of tiles: a patch needs 8 x 8 pixels")
    patches = []
    for _ in range(int(num_patches)):
        i = int(randi(ink.shape[0] - rows + 1)) - 1
        j = int(randi(ink.shape[1] - cols + 1)) - 1
        patches.append(ink[i:i + rows, j:j + cols])
    return patches


def local_peaks(v):
    """Local maxima of a vector and their prominences.

    A peak is a sample (the first of a flat top) higher than the sample before it and than the
    first different sample after it; the first and last samples are never peaks. The prominence
    is the height of the peak above the higher of the two minima between it and the nearest
    higher samples on its left and on its right (or the ends of the vector).

    Returns
    -------
    indexes : ndarray of int
        Peak indexes (0-based), increasing.
    prominences : ndarray
        Their prominences (units of v).
    """
    v = np.asarray(v, dtype=float).ravel()
    n = v.size
    indexes = []
    prominences = []
    i = 1
    while i < n - 1:
        if v[i] > v[i - 1]:
            # End of the flat top that starts at i
            j = i
            while j < n - 1 and v[j + 1] == v[i]:
                j += 1
            if j < n - 1 and v[j + 1] < v[i]:
                # Lowest sample down to the nearest higher sample, on each side
                left = v[i]
                k = i - 1
                while k >= 0 and v[k] <= v[i]:
                    left = min(left, v[k])
                    k -= 1
                right = v[i]
                k = j + 1
                while k < n and v[k] <= v[i]:
                    right = min(right, v[k])
                    k += 1
                indexes.append(i)
                prominences.append(v[i] - max(left, right))
            i = j + 1
        else:
            i += 1
    return np.array(indexes, dtype=int), np.array(prominences, dtype=float)
