"""Unit tests of oset.ecg.delineation.tangent_baseline_bound (moved out of half_gaussian_bounds, OSET review item
65).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib

import numpy as np

from oset.ecg.delineation.segment_line import segment_line
from oset.ecg.delineation.tangent_baseline_bound import tangent_baseline_bound

FS = 500.0              # Hz
N = 600                 # samples
PEAK = 300              # sample of the wave's peak
SD = 30.0               # samples, width of the Gaussian wave
AMP_UV = 300.0          # uV
LEVEL_UV = 10.0         # uV, the baseline
TOL = 1.0               # samples, accepted error


def _wave():
    t = np.arange(N, dtype=float)
    return LEVEL_UV + AMP_UV * np.exp(-0.5 * ((t - PEAK) / SD) ** 2)


def test_gaussian_meets_its_level_two_widths_out():
    x = _wave()
    assert abs(tangent_baseline_bound(x, FS, PEAK, 50, 550, +1, "right", LEVEL_UV) - (PEAK + 2 * SD)) < TOL
    assert abs(tangent_baseline_bound(x, FS, PEAK, 50, 550, +1, "left", LEVEL_UV) - (PEAK - 2 * SD)) < TOL


def test_negative_wave_and_line_baseline():
    x = -_wave()
    flat = segment_line(x, 500, 590)
    t = tangent_baseline_bound(x, FS, PEAK, 50, 550, -1, "right", line=flat)
    assert abs(t - (PEAK + 2 * SD)) < TOL


def test_no_baseline_or_nan_level_is_none():
    x = _wave()
    assert tangent_baseline_bound(x, FS, PEAK, 50, 550, +1, "right") is None
    assert tangent_baseline_bound(x, FS, PEAK, 50, 550, +1, "right", float("nan")) is None
    assert importlib.import_module("oset.ecg.delineation.half_gaussian_bounds").tangent_baseline_bound is tangent_baseline_bound
