"""
ecg_image_to_sequence - Time series of a trace drawn in an image: the row with the most ink in every column.

Revision History:
    2022: First release (ECG-Image-Kit)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the plots are dropped; the image
        borders are replicated in the smoothing.

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._ecg_image_common import ink_density

_METHODS = ("max_finder", "moving_average", "hor_smoothing", "all_left_right_neighbors",
            "combined_all_neighbors")


def _smooth(ink, kernel):
    """Weighted mean of the neighbors of each pixel (kernel of odd sizes; the borders are replicated)."""
    kernel = np.atleast_2d(np.asarray(kernel, dtype=float))
    hr, hc = kernel.shape[0] // 2, kernel.shape[1] // 2
    padded = np.pad(ink, ((hr, hr), (hc, hc)), mode="edge")
    out = np.zeros(ink.shape)
    for i in range(kernel.shape[0]):
        for j in range(kernel.shape[1]):
            if kernel[i, j] != 0:
                out += kernel[i, j] * padded[i:i + ink.shape[0], j:j + ink.shape[1]]
    return out / kernel.sum()


def ecg_image_to_sequence(img, method="moving_average", wlen=3, dark_foreground=True):
    """Time series of a trace drawn in an image: the row with the most ink in every column.

    The ink density is smoothed over neighboring pixels, which favors the rows that continue the
    trace of the adjacent columns over isolated dark pixels, and the row of the maximum of each
    column is taken as the amplitude of the trace at that column.

    Parameters
    ----------
    img : array_like, shape (rows, columns) or (rows, columns, 3)
        Image of a single trace (gray levels or RGB, any numeric type), with the grid removed or
        lighter than the trace.
    method : str, optional
        'max_finder': no smoothing; 'moving_average' (default): mean of a ``wlen`` x ``wlen``
        square; 'hor_smoothing': mean of ``wlen`` pixels of the row; 'all_left_right_neighbors':
        mean of the pixel and its six neighbors of the left and right columns;
        'combined_all_neighbors': the minimum of the three-pixel means along the row and the
        two diagonals.
    wlen : int, optional
        Window of 'moving_average' and 'hor_smoothing' in pixels, an odd number. Default 3.
    dark_foreground : bool, optional
        True (default) for a dark trace on a bright background, False for a bright trace on a
        dark background.

    Returns
    -------
    data : ndarray, shape (columns,)
        Height of the trace above the bottom row of the image, in pixels (0 at the bottom row).
        Divide by the number of pixels per mV (and the column index by the number of pixels per
        second, see the ``ecg_image_grid_size_*`` functions) for physical units.

    Raises
    ------
    ValueError
        For an unknown method, an even or nonpositive window, and an image that is constant or
        not two-dimensional.

    Notes
    -----
    Every column gives a value, also where the trace is missing. Where the trace is steep and
    covers many rows of a column, the first (highest) of the rows with the largest density is
    returned.

    References
    ----------
    Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA, Sameni R.
    ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep learning-based
    electrocardiogram digitization. Physiological Measurement, 2024; 45(5): 055019,
    doi:10.1088/1361-6579/ad4954.

    Examples
    --------
    >>> import numpy as np
    >>> img = np.full((5, 4), 255, dtype=np.uint8)
    >>> img[[4, 3, 1, 0], [0, 1, 2, 3]] = 0  # a dark trace that rises from the bottom row
    >>> ecg_image_to_sequence(img, "max_finder").tolist()
    [0.0, 1.0, 3.0, 4.0]
    """
    if method not in _METHODS:
        raise ValueError(f"method must be one of {_METHODS}")
    if wlen < 1 or wlen != int(wlen) or int(wlen) % 2 == 0:
        raise ValueError("wlen must be a positive odd integer (pixels)")
    wlen = int(wlen)
    ink = ink_density(img, dark_foreground)

    if method == "moving_average":
        ink = _smooth(ink, np.ones((wlen, wlen)))
    elif method == "hor_smoothing":
        ink = _smooth(ink, np.ones((1, wlen)))
    elif method == "all_left_right_neighbors":
        ink = _smooth(ink, [[1, 0, 1], [1, 1, 1], [1, 0, 1]])
    elif method == "combined_all_neighbors":
        ink = np.minimum(np.minimum(_smooth(ink, [[1, 1, 1]]), _smooth(ink, np.eye(3))),
                         _smooth(ink, np.eye(3)[::-1]))

    # Row with the most ink, converted to a height (rows are counted from the top)
    return (ink.shape[0] - 1 - np.argmax(ink, axis=0)).astype(float)
