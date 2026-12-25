"""Unit tests of saturation_recovery (under development; moved from python/tests/unit/test_misc.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))  # under-development/saturation-recovery
from saturation_recovery import saturation_recovery  # noqa: E402


def test_recovers_a_clipped_sinusoid():
    t = np.arange(1000) / 250
    s = np.clip(np.sin(2 * np.pi * 2 * t), -0.8, 0.8)
    y = saturation_recovery(s, -0.79, 0.79, 30, None, 0.05)  # thresholds inside the clipping level (TODO 1)
    assert np.max(y) > 0.85
    with pytest.warns(UserWarning):  # not saturated
        saturation_recovery(s, -2, 2, 1, None, 0.05)
