"""Unit tests of ecg_image_to_sequence: a trace with a known height in every column, with each smoothing method,
both polarities, gray-level and RGB images, a noisy background, the trace of a real ECG (ecg_0001) drawn on a grid
and recovered, and input validation. Mirrored by matlab/tests/unit/test_ecg_image_to_sequence.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from oset._compat import rand
from oset.ecg.image import ecg_image_grid_size_margdist, ecg_image_to_sequence
from oset.generic.random import rng

pytestmark = pytest.mark.unit
METHODS = ("max_finder", "moving_average", "hor_smoothing", "all_left_right_neighbors", "combined_all_neighbors")
T = np.arange(400)
Y = np.floor(50 + 30 * np.sin(T / 25) + 0.5).astype(int)  # height of the trace above the bottom row (pixels)


def _trace_image():
    img = np.full((101, 400), 255, dtype=np.uint8)
    img[100 - Y, T] = 0
    return img


@pytest.mark.parametrize("method", METHODS)
def test_known_trace(method):
    img = _trace_image()
    # a window of 3 pixels along the row covers up to 3 rows of a trace with a slope of 1.2 pixels per column
    tol = 2 if method == "hor_smoothing" else 1
    data = ecg_image_to_sequence(img, method)
    assert data.shape == (400,) and np.max(np.abs(data - Y)) <= tol
    # a bright trace on a dark background, and an RGB image
    assert np.array_equal(ecg_image_to_sequence(255 - img, method, 3, False), data)
    assert np.array_equal(ecg_image_to_sequence(np.stack([img] * 3, axis=2), method), data)
    assert np.array_equal(ecg_image_to_sequence(img.astype(float) / 255, method), data)


def test_default_and_exact_methods():
    img = _trace_image()
    assert np.array_equal(ecg_image_to_sequence(img), ecg_image_to_sequence(img, "moving_average", 3, True))
    assert np.array_equal(ecg_image_to_sequence(img, "max_finder"), Y)
    # bottom and top rows are heights 0 and rows - 1
    corners = np.full((5, 4), 255, dtype=np.uint8)
    corners[[4, 3, 1, 0], [0, 1, 2, 3]] = 0
    assert ecg_image_to_sequence(corners, "max_finder").tolist() == [0, 1, 3, 4]


def test_smoothing_rejects_isolated_pixels():
    # background noise darker than a third of the trace in places, and isolated black pixels far from the trace
    rng(4)
    img = _trace_image().astype(float)
    img = np.clip(img - 80 * rand(101, 400), 0, 255)
    img[5, ::7] = 0
    raw = ecg_image_to_sequence(img, "max_finder")
    smooth = ecg_image_to_sequence(img, "moving_average", 3)
    assert np.max(np.abs(raw - Y)) > 20  # the isolated pixels are taken for the trace
    assert np.max(np.abs(smooth - Y)) <= 1


def test_real_ecg_on_a_grid():
    # 2 s of ecg_0001 (1000 Hz) drawn at 200 pixels/s on a page with a grid of 10 pixels, lighter than the trace
    rec = sio.loadmat(Path(__file__).resolve().parents[3] / "datasets" / "sample-data" / "ecg_0001.mat")
    ecg = rec["data"].astype(float).ravel()[:2000:5]
    height = 20 + np.floor(150 * (ecg - ecg.min()) / np.ptp(ecg) + 0.5).astype(int)  # pixels above the bottom row
    img = np.ones((191, 400))
    img[:, ::10] = 0.8
    img[::10, :] = 0.8
    # vertical strokes join the successive samples, as a pen does
    for k in range(400):
        lo, hi = sorted((height[k], height[min(k + 1, 399)]))
        img[190 - hi:190 - lo + 1, k] = 0
    data = ecg_image_to_sequence(img, "max_finder")
    # the highest ink of the column: the larger of the sample and of the next one
    assert np.array_equal(data, np.maximum(height, np.append(height[1:], height[-1])))
    assert np.corrcoef(data, ecg)[0, 1] > 0.98 and np.corrcoef(ecg_image_to_sequence(img), ecg)[0, 1] > 0.98
    rng(0)
    assert np.allclose(ecg_image_grid_size_margdist(img, blur_fraction=None), 10, atol=0.3)


def test_bad_inputs():
    img = _trace_image()
    with pytest.raises(ValueError, match="method must be one of"):
        ecg_image_to_sequence(img, "median")
    for wlen in (0, 2, 2.5):
        with pytest.raises(ValueError, match="wlen must be a positive odd integer"):
            ecg_image_to_sequence(img, "moving_average", wlen)
    with pytest.raises(ValueError, match="img is constant"):
        ecg_image_to_sequence(np.zeros((10, 10)))
    with pytest.raises(ValueError, match="gray-level or RGB"):
        ecg_image_to_sequence(np.zeros((10, 10, 5)))
