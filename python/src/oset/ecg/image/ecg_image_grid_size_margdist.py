"""
ecg_image_grid_size_margdist - Grid size of an ECG image from the marginal distributions of the ink density.

Revision History:
    2023: First release (ECG-Image-Kit)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: gray-level and RGB images are
        processed with the same polarity (they had opposite polarities); the first output is
        the horizontal period and the second the vertical one (they were swapped); the minimum
        peak prominence is relative to the range of the profile (the earlier rule kept noise
        peaks); the clustering is a deterministic one-dimensional k-means; the edge detection
        option and the plots are dropped.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._ecg_image_common import flatten_background, local_peaks, random_patches


def _kmeans_1d(a, k):
    """Labels of a one-dimensional k-means (Lloyd iterations from the means of k equal-count groups)."""
    order = np.argsort(a, kind="stable")
    s = a[order]
    edges = np.floor(np.arange(k + 1) * a.size / k + 0.5).astype(int)
    centers = np.array([s[edges[c]:edges[c + 1]].mean() if edges[c + 1] > edges[c] else np.nan for c in range(k)])
    labels = np.full(a.size, -1)
    for _ in range(100):
        if np.any(np.isnan(centers)):
            return None  # an empty cluster: no partition in k clusters
        new = np.argmin(np.abs(a[:, None] - centers[None, :]), axis=1)  # ties go to the lower center
        if np.array_equal(new, labels):
            break
        labels = new
        centers = np.array([a[labels == c].mean() if np.any(labels == c) else np.nan for c in range(k)])
    return labels


def _best_clusters(amp, max_clusters):
    """Cluster labels of the peak amplitudes, with the Calinski-Harabasz choice of their number."""
    best = -np.inf
    labels = np.zeros(amp.size, dtype=int)
    total = np.sum((amp - amp.mean()) ** 2)
    for k in range(2, min(int(max_clusters), np.unique(amp).size - 1) + 1):
        lab = _kmeans_1d(amp, k)
        if lab is None:
            continue
        within = sum(np.sum((amp[lab == c] - amp[lab == c].mean()) ** 2) for c in range(k))

        # Between-cluster over within-cluster variance, each per degree of freedom
        between_var = (total - within) / (k - 1)
        within_var = max(within / (amp.size - k), np.finfo(float).tiny)
        score = between_var / within_var
        if score > best:
            best = score
            labels = lab
    return labels


def _spacing(profiles, max_clusters, middle, min_prominence):
    """Typical distance between the line peaks of the marginal profiles (NaN if none)."""
    amps = []
    gaps = []
    for v in profiles:
        # Peaks above the noise between the lines, relative to the contrast of this patch
        lo, hi = np.percentile(v, [2, 98])
        loc, prom = local_peaks(v)
        loc = loc[prom >= min_prominence * (hi - lo)]

        # Each distance is paired with the amplitude of its second line
        amps.extend(v[loc[1:]])
        gaps.extend(np.diff(loc))
    amps = np.array(amps, dtype=float)
    gaps = np.array(gaps, dtype=float)
    if gaps.size == 0:
        return np.nan

    # Separate coarse lines, fine lines and residual traces by their amplitude
    labels = _best_clusters(amps, max_clusters)

    # The grid lines are the cluster with the most regular spacing (single gaps are not evidence)
    groups = [gaps[labels == c] for c in np.unique(labels)]
    groups = [g for g in groups if g.size > 2] or [gaps]
    cv = [g.std() / g.mean() for g in groups]
    g = groups[int(np.argmin(cv))]

    # Trimmed mean, against missed lines (double distances) and spurious ones
    lo, hi = np.percentile(g, [50 - middle / 2, 50 + middle / 2])
    return float(g[(g >= lo) & (g <= hi)].mean())


def ecg_image_grid_size_margdist(img, num_tiles=4, num_patches=100, max_clusters=3, middle=50.0,
                                 min_prominence=0.2, blur_fraction=0.1, k_sigma=0.7):
    """Grid size of an ECG image from the marginal distributions of the ink density.

    In a patch of the image, the ink density averaged over the rows (or the columns) has a peak
    at every vertical (or horizontal) grid line, while the ECG traces and the text, which cross
    the rows and columns, are averaged out. The distances between successive peaks are pooled
    over random patches, the peaks are clustered by amplitude (one-dimensional k-means, with the
    number of clusters that maximizes the Calinski-Harabasz index), and the cluster with the
    most regular distances (smallest coefficient of variation) is taken as the grid. The
    estimate is the mean of the central part of its distances.

    Parameters
    ----------
    img : array_like, shape (rows, columns) or (rows, columns, 3)
        ECG image (gray levels or RGB, any numeric type), dark lines on a bright background,
        with the grid parallel to the image borders.
    num_tiles : int, optional
        The patches are 1/num_tiles of the image in each direction. Default 4.
    num_patches : int, optional
        Number of random patches. Default 100.
    max_clusters : int, optional
        Maximum number of peak clusters; 1 disables the clustering. Default 3 (coarse lines,
        fine lines and other marks).
    middle : float, optional
        Central percentage of the distances that is averaged, above 0 up to 100. Default 50 (the
        interquartile range).
    min_prominence : float, optional
        Minimum prominence of a line peak, as a fraction of the 2nd to 98th percentile range of
        the profile. Default 0.2, which rejects the noise between the lines.
    blur_fraction : float or None, optional
        Standard deviation of the Gaussian blur that estimates the shadows of the page, as a
        fraction of the mean of the image height and width; None or NaN: no shadow removal. Default
        0.1.
    k_sigma : float or None, optional
        Soft saturation level of the density, in standard deviations, which limits the weight
        of the dark traces; None or NaN: no saturation. Default 0.7.

    Returns
    -------
    period_x : float
        Distance between the vertical grid lines in pixels (along the columns, the time axis);
        NaN if no line is found.
    period_y : float
        Distance between the horizontal grid lines in pixels (along the rows, the amplitude
        axis); NaN if no line is found.

    Raises
    ------
    ValueError
        For an image that is constant, not two-dimensional or too small for the patches, and
        an option out of range.

    Notes
    -----
    The patches are drawn from the random stream of OSET: seed it with
    ``oset.generic.random.rng`` for reproducible results (the same patches as MATLAB after the
    same seed). Where both grids are visible the estimate is normally the fine grid; identify
    it with the image resolution or ``ecg_image_grid_size_paper``.

    References
    ----------
    Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA, Sameni R.
    ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep learning-based
    electrocardiogram digitization. Physiological Measurement, 2024; 45(5): 055019,
    doi:10.1088/1361-6579/ad4954.

    Examples
    --------
    >>> period_x, period_y = ecg_image_grid_size_margdist(img)  # doctest: +SKIP
    """
    if max_clusters < 1 or max_clusters != int(max_clusters):
        raise ValueError("max_clusters must be a positive integer")
    if not 0 < middle <= 100:
        raise ValueError("middle must be above 0 and at most 100 (percent)")
    if not min_prominence >= 0:
        raise ValueError("min_prominence must be nonnegative")

    # Even background, so that the line contrast is the same over the page
    ink = flatten_background(img, blur_fraction, k_sigma)
    patches = random_patches(ink, num_tiles, num_patches)

    # Average over the rows for the vertical lines, and over the columns for the horizontal lines
    period_x = _spacing([p.mean(axis=0) for p in patches], max_clusters, middle, min_prominence)
    period_y = _spacing([p.mean(axis=1) for p in patches], max_clusters, middle, min_prominence)
    return period_x, period_y
