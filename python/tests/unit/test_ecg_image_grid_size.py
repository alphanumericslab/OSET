"""Unit tests of the grid size estimators of ECG images (ecg_image_grid_size_margdist, _spectral, _matched_filter
and _paper) on synthetic pages with a known grid: gray-level and RGB pages, unequal horizontal and vertical periods
(which identify the axis of each output), with and without the coarse grid, the options, reproducibility with the
seed, and input validation. Mirrored by matlab/tests/unit/test_ecg_image_grid_size.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset._compat import rand
from oset.ecg.image import (
    ecg_image_grid_size_margdist,
    ecg_image_grid_size_matched_filter,
    ecg_image_grid_size_paper,
    ecg_image_grid_size_spectral,
)
from oset.generic.random import rng

pytestmark = pytest.mark.unit


def ecg_page(px, py, rgb=False, shadow=True, coarse=True):
    """Page of 600 x 800 pixels (uint8): a fine grid of px x py pixels, a darker grid every five lines, three
    traces two pixels thick, a shadow (the left side is darker) and uniform noise."""
    img = np.ones((600, 800))
    img[:, ::px] = 0.75
    img[::py, :] = 0.75
    if coarse:
        img[:, ::5 * px] = 0.55
        img[::5 * py, :] = 0.55
    t = np.arange(800)
    for row in (150, 300, 450):
        y = row - np.floor(60 * np.exp(-((t % 130) - 60) ** 2 / 18) + 12 * np.exp(-((t % 130) - 95) ** 2 / 90) + 0.5)
        for k in range(2):
            img[y.astype(int) + k, t] = 0.05
    if shadow:
        img = img * (0.6 + 0.4 * t / 800)
    rng(0)
    img = np.clip(img + 0.07 * (rand(600, 800) - 0.5), 0, 1)
    img = np.floor(255 * img + 0.5).astype(np.uint8)
    return np.stack([img] * 3, axis=2) if rgb else img


@pytest.mark.parametrize("rgb", [False, True])
def test_margdist(rgb):
    # unequal periods identify the axis of each output: 8 pixels along the columns, 11 along the rows
    rng(1)
    period_x, period_y = ecg_image_grid_size_margdist(ecg_page(8, 11, rgb))
    assert period_x == pytest.approx(8, abs=0.3) and period_y == pytest.approx(11, abs=0.3)
    for size in (6, 12, 15):
        rng(1)
        assert np.allclose(ecg_image_grid_size_margdist(ecg_page(size, size, rgb)), size, atol=0.3)


def test_margdist_options():
    img = ecg_page(8, 11, shadow=False)
    for args in ((3, 40), (4, 100, 1), (4, 100, 3, 100), (4, 100, 3, 50, 0.3), (4, 50, 3, 50, 0.2, None, None),
                 (4, 50, 3, 50, 0.2, np.nan, np.nan)):
        rng(2)
        assert np.allclose(ecg_image_grid_size_margdist(img, *args), (8, 11), atol=0.3), args
    # a page without lines along the rows: no vertical period
    lines = np.ones((240, 320))
    lines[:, ::8] = 0
    rng(2)
    period_x, period_y = ecg_image_grid_size_margdist(lines, blur_fraction=None, k_sigma=None)
    assert period_x == 8 and np.isnan(period_y)


@pytest.mark.parametrize("rgb", [False, True])
def test_spectral(rgb):
    rng(1)
    periods_x, periods_y = ecg_image_grid_size_spectral(ecg_page(8, 11, rgb))
    # the fine grid is among the most prominent candidates, with a subpixel accuracy
    assert np.min(np.abs(periods_x[:6] - 8)) < 0.15 and np.min(np.abs(periods_y[:6] - 11)) < 0.15
    # the other leading candidates are harmonics of the fine or of the coarse grid (40 and 55 pixels)
    ratio = 40 / periods_x[:3]
    assert np.max(np.abs(ratio - np.round(ratio))) < 0.1
    rng(1)
    periods_x, periods_y = ecg_image_grid_size_spectral(ecg_page(8, 11, rgb, coarse=False))
    assert np.min(np.abs(periods_x[:3] - 8)) < 0.15 and np.min(np.abs(periods_y[:3] - 11)) < 0.15


def test_spectral_options():
    img = ecg_page(8, 11)
    for args in ((4, 30), (5, 60, 3), (5, 60, 1, None), (5, 60, 1, 0.3, "mean"), (5, 60, 1, 0.3, "median", None, None)):
        rng(3)
        periods_x, periods_y = ecg_image_grid_size_spectral(img, *args)
        assert np.min(np.abs(periods_x - 8)) < 0.2 and np.min(np.abs(periods_y - 11)) < 0.2, args
    # a higher minimum prominence keeps fewer candidates
    rng(3)
    few = ecg_image_grid_size_spectral(img, min_prominence=6)[0]
    rng(3)
    many = ecg_image_grid_size_spectral(img, min_prominence=0.5)[0]
    assert few.size < many.size and np.array_equal(few, many[:few.size])


@pytest.mark.parametrize("rgb", [False, True])
def test_matched_filter(rgb):
    rng(1)
    grid_sizes, prominences, sizes, power = ecg_image_grid_size_matched_filter(ecg_page(9, 9, rgb))
    assert np.array_equal(sizes, np.arange(2, 31)) and power.shape == sizes.shape
    assert np.all(np.diff(prominences) <= 0) and grid_sizes.size == prominences.size
    # the grid period and its multiples are the local maxima of the power
    assert grid_sizes[0] == 9 and set(grid_sizes) >= {9, 18, 27}
    rng(1)
    grid_sizes, _, sizes, _ = ecg_image_grid_size_matched_filter(ecg_page(12, 12, rgb), 5, 40, 3, 8, 90)
    assert grid_sizes[0] == 12 and sizes[0] == 5 and sizes[-1] == 40


def test_reproducible_with_the_seed():
    img = ecg_page(8, 11)
    rng(7)
    a = ecg_image_grid_size_spectral(img, num_patches=20)
    rng(7)
    b = ecg_image_grid_size_spectral(img, num_patches=20)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    rng(7)
    c = ecg_image_grid_size_matched_filter(img, num_patches=4)
    rng(7)
    d = ecg_image_grid_size_matched_filter(img, num_patches=4)
    assert np.array_equal(c[3], d[3])


def test_paper():
    assert ecg_image_grid_size_paper(2794, 279.4) == pytest.approx((50, 10))
    assert ecg_image_grid_size_paper(2200, 297, 10, 2) == pytest.approx((2200 / 29.7, 2200 / 148.5))
    for args in ((0, 279.4), (2794, -1), (2794, 279.4, 0), (2794, np.nan)):
        with pytest.raises(ValueError, match="must be positive"):
            ecg_image_grid_size_paper(*args)


def test_bad_inputs():
    img = ecg_page(8, 11)
    for func in (ecg_image_grid_size_margdist, ecg_image_grid_size_spectral, ecg_image_grid_size_matched_filter):
        with pytest.raises(ValueError, match="img is constant"):
            func(np.ones((100, 100)))
        with pytest.raises(ValueError, match="gray-level or RGB"):
            func(np.ones((10, 10, 2)))
        with pytest.raises(ValueError, match="too small"):
            func(img[:20, :20])
        with pytest.raises(ValueError, match="NaN"):
            func(np.where(np.eye(100) > 0, np.nan, 1.0))
        with pytest.raises(ValueError, match="num_tiles and num_patches"):
            func(img, num_tiles=0)
        with pytest.raises(ValueError, match="blur_fraction must be positive"):
            func(img, blur_fraction=-1)
        with pytest.raises(ValueError, match="k_sigma must be positive"):
            func(img, k_sigma=0)
    with pytest.raises(ValueError, match="max_clusters"):
        ecg_image_grid_size_margdist(img, max_clusters=0)
    with pytest.raises(ValueError, match="middle must be"):
        ecg_image_grid_size_margdist(img, middle=0)
    with pytest.raises(ValueError, match="min_prominence"):
        ecg_image_grid_size_margdist(img, min_prominence=-1)
    with pytest.raises(ValueError, match="average must be"):
        ecg_image_grid_size_spectral(img, average="MAX")
    with pytest.raises(ValueError, match="window_sigma"):
        ecg_image_grid_size_spectral(img, window_sigma=0)
    with pytest.raises(ValueError, match="min_size < max_size"):
        ecg_image_grid_size_matched_filter(img, 1, 30)
    with pytest.raises(ValueError, match="power_prctile"):
        ecg_image_grid_size_matched_filter(img, power_prctile=101)
