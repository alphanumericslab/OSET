"""Unit tests of oset.ecg.delineation.segment_line (moved out of half_gaussian_bounds, OSET review item 65).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib

import numpy as np
import pytest

from oset.ecg.delineation.segment_line import segment_line

N = 100                 # samples
SLOPE = 0.5             # uV per sample
OFFSET = -3.0           # uV at sample 0


def test_line_through_a_straight_segment():
    x = OFFSET + SLOPE * np.arange(N, dtype=float)
    m, c = segment_line(x, 20, 60)
    assert m == pytest.approx(SLOPE) and c == pytest.approx(OFFSET)


def test_short_and_empty_segments():
    x = np.arange(N, dtype=float)
    assert segment_line(x, 10, 11) == (0.0, 10.5)          # fewer than 3 samples: the mean, slope 0
    assert segment_line(x, 60, 50) is None
    assert importlib.import_module("oset.ecg.delineation.half_gaussian_bounds").segment_line is segment_line
