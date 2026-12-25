"""Unit tests of oset.ecg.delineation.model_curve (moved out of half_gaussian_bounds, OSET review item 65).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib

import numpy as np

from oset.ecg.delineation.half_gaussian_bounds import half_gaussian_bounds
from oset.ecg.delineation.model_curve import model_curve

FS = 500.0              # Hz
N = 600                 # samples
PEAK = 300              # sample of the wave's peak
SD = 30.0               # samples
AMP_UV = 300.0          # uV
TOL_UV = 1.0            # uV, accepted model error on a noiseless Gaussian


def _wave():
    t = np.arange(N, dtype=float)
    return AMP_UV * np.exp(-0.5 * ((t - PEAK) / SD) ** 2)


def test_half_gaussian_model_reproduces_the_wave():
    x = _wave()
    hg = half_gaussian_bounds(x, FS, PEAK, 0, N - 1)
    right = model_curve(x, N, hg=hg, side="right")
    assert right.shape == (N,) and np.max(np.abs(right[PEAK:] - x[PEAK:])) < TOL_UV
    left = model_curve(x, N, hg=hg, side="left")
    assert np.max(np.abs(left[:PEAK + 1] - x[:PEAK + 1])) < TOL_UV


def test_polynomial_model_is_nan_outside_its_segment():
    x = _wave()
    a, b, order = PEAK, PEAK + 60, 3            # samples, samples, polynomial order
    out = model_curve(x, N, poly=(a, b, order))
    assert np.all(np.isnan(out[:a])) and np.all(np.isnan(out[b + 1:])) and np.all(np.isfinite(out[a:b + 1]))


def test_side_not_fitted_and_no_model_are_none():
    x = _wave()
    short = half_gaussian_bounds(x, FS, PEAK, PEAK - 1, N - 1)      # left side not fitted: NaN fit fields
    assert model_curve(x, N, hg=short, side="left") is None
    assert model_curve(x, N) is None
    assert importlib.import_module("oset.ecg.delineation.half_gaussian_bounds").model_curve is model_curve
