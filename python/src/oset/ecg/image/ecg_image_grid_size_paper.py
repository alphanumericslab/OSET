"""
ecg_image_grid_size_paper - Grid size of an ECG image, in pixels, from the width of the paper.

Revision History:
    2023: First release (ECG-Image-Kit)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the paper width is in mm only;
        the sizes of the coarse and fine grids in mm are inputs.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def ecg_image_grid_size_paper(num_columns, paper_width_mm, coarse_mm=5.0, fine_mm=1.0):
    """Grid size of an ECG image, in pixels, from the width of the paper.

    On the standard ECG paper the coarse grid is 5 mm (0.2 s at 25 mm/s and 0.5 mV at 10 mm/mV)
    and the fine grid is 1 mm (40 ms and 0.1 mV). When the image covers the full width of the
    paper, without cropping or margins, the number of pixels per mm is the image width over the
    paper width, which gives the two grid periods in pixels. It is the reference against which
    the candidate periods of the image-based estimators (``ecg_image_grid_size_spectral``,
    ``ecg_image_grid_size_matched_filter``) are identified as the coarse or the fine grid.

    Parameters
    ----------
    num_columns : int
        Width of the image in pixels (``img.shape[1]``).
    paper_width_mm : float
        Size of the paper along the image columns in mm: 279.4 for US letter and 297 for A4, in
        landscape.
    coarse_mm : float, optional
        Period of the coarse grid in mm. Default 5.
    fine_mm : float, optional
        Period of the fine grid in mm. Default 1.

    Returns
    -------
    coarse : float
        Period of the coarse grid in pixels.
    fine : float
        Period of the fine grid in pixels.

    Raises
    ------
    ValueError
        When a size is not positive and finite.

    References
    ----------
    Shivashankara KK, Deepanshi, Mehri Shervedani A, Clifford GD, Reyna MA, Sameni R.
    ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep learning-based
    electrocardiogram digitization. Physiological Measurement, 2024; 45(5): 055019,
    doi:10.1088/1361-6579/ad4954.

    Examples
    --------
    A US letter page in landscape scanned at 254 dots per inch (10 pixels per mm):

    >>> ecg_image_grid_size_paper(2794, 279.4)
    (50.0, 10.0)
    """
    sizes = np.array([num_columns, paper_width_mm, coarse_mm, fine_mm], dtype=float)
    if sizes.size != 4 or not np.all(np.isfinite(sizes) & (sizes > 0)):
        raise ValueError("the image width, the paper width and the grid sizes must be positive scalars")

    # Pixels per mm of an image that spans the whole paper width
    pixels_per_mm = float(num_columns) / float(paper_width_mm)
    return float(coarse_mm) * pixels_per_mm, float(fine_mm) * pixels_per_mm
