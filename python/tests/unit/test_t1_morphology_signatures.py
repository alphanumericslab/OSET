"""Item 163: the Python arguments of t_wave_morphology and st_segment_shape follow the MATLAB order.

t_wave_morphology(x, fs, t_start, t_peak, t_offset, params=None, *, level=0.0, u_peak=None) and
st_segment_shape(x, fs, j_index, params=None, *, st_end=None, t_peak=None, level=0.0): `params` is the 6th (4th)
positional argument, as in MATLAB, and the levels and points are keyword-only (MATLAB name-value options). Mirrored by
matlab/tests/unit/test_t1_morphology_signatures.m on the same synthetic beat (indexes there are 1-based).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import inspect

import numpy as np
import pytest

from oset.ecg.morphology.st_segment_shape import st_segment_shape
from oset.ecg.morphology.t_wave_morphology import t_wave_morphology

FS = 500.0                      # Hz
N = 400                         # samples of the synthetic beat
T_CENTRE, T_WIDTH, T_UV = 200, 25.0, 300.0  # samples, samples, uV: Gaussian T wave
T_START, T_OFFSET = 150, 260    # 0-based T window
J_INDEX = 120                   # 0-based J point
LEVEL = 50.0                    # uV: a reference level passed by keyword


def _beat():
    k = np.arange(N)
    return T_UV * np.exp(-0.5 * ((k - T_CENTRE) / T_WIDTH) ** 2)


def test_signatures_match_matlab_order():
    assert list(inspect.signature(t_wave_morphology).parameters) == [
        "x", "fs", "t_start", "t_peak", "t_offset", "params", "level", "u_peak"]
    assert list(inspect.signature(st_segment_shape).parameters) == [
        "x", "fs", "j_index", "params", "st_end", "t_peak", "level"]


def test_t_wave_params_is_the_sixth_positional_argument():
    x = _beat()
    default = t_wave_morphology(x, FS, T_START, T_CENTRE, T_OFFSET)
    loose = t_wave_morphology(x, FS, T_START, T_CENTRE, T_OFFSET, {"flat_uV": 1000.0})
    assert default["flat"] is False
    assert loose["flat"] is True      # the positional dict is params (before: it was taken as the level)


def test_t_wave_level_and_u_peak_are_keyword_only():
    x = _beat()
    with pytest.raises(TypeError):
        t_wave_morphology(x, FS, T_START, T_CENTRE, T_OFFSET, None, LEVEL)
    base = t_wave_morphology(x, FS, T_START, T_CENTRE, T_OFFSET)
    shifted = t_wave_morphology(x, FS, T_START, T_CENTRE, T_OFFSET, None, level=LEVEL, u_peak=None)
    assert shifted["pos_uV"] == pytest.approx(base["pos_uV"] - LEVEL, abs=1e-9)


def test_st_params_is_the_fourth_positional_argument():
    x = _beat()
    default = st_segment_shape(x, FS, J_INDEX)
    loose = st_segment_shape(x, FS, J_INDEX, {"horizontal_uV": 1.0e6})
    assert default["slope"] == "upsloping"
    assert loose["slope"] == "horizontal"  # the positional dict is params (before: it was taken as st_end)


def test_st_points_and_level_are_keyword_only():
    x = _beat()
    with pytest.raises(TypeError):
        st_segment_shape(x, FS, J_INDEX, None, T_CENTRE - 20)
    base = st_segment_shape(x, FS, J_INDEX, None, st_end=T_CENTRE - 20, t_peak=T_CENTRE)
    shifted = st_segment_shape(x, FS, J_INDEX, None, st_end=T_CENTRE - 20, t_peak=T_CENTRE, level=LEVEL)
    assert shifted["j_uV"] == pytest.approx(base["j_uV"] - LEVEL, abs=1e-9)
    assert shifted["change_uV"] == pytest.approx(base["change_uV"], abs=1e-9)


def test_column_beat_is_one_beat():
    # a 2-D N x 1 beat gives the same result as a 1-D beat, as in MATLAB (it raised "object too deep")
    x = _beat()
    assert t_wave_morphology(x[:, None], FS, T_START, T_CENTRE, T_OFFSET) == \
        t_wave_morphology(x, FS, T_START, T_CENTRE, T_OFFSET)
    assert st_segment_shape(x[:, None], FS, J_INDEX) == st_segment_shape(x, FS, J_INDEX)
