"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_detections_r106.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.morphology.rs_interval import rs_interval

FS = 500.0


def test_rs_interval_function():
    qrs_onset, q_peak, r_peak, s_peak = 228, 235, 250, 260     # samples
    waves = [{"name": "Q", "sign": -1, "peak": q_peak}, {"name": "R", "sign": 1, "peak": r_peak},
             {"name": "S", "sign": -1, "peak": s_peak}]
    expected_ms = 1000.0 * (s_peak - qrs_onset) / FS          # ms
    # qRS: an RS complex only by the 5.0.0 reading (rs_definition "any_r_then_s"), not by Brugada et al. 1991
    r = rs_interval(waves, qrs_onset, FS, "any_r_then_s")
    assert r["rs"] is True and r["interval_ms"] == pytest.approx(expected_ms)
    q = rs_interval(waves, qrs_onset, FS)
    assert q["rs"] is False and np.isnan(q["interval_ms"])
    r = rs_interval(waves[1:], qrs_onset, FS)                  # RS: the default definition
    assert r["rs"] is True and r["interval_ms"] == pytest.approx(expected_ms)
    no_s = rs_interval([{"name": "R", "sign": 1, "peak": r_peak}], qrs_onset, FS)
    assert no_s["rs"] is False and np.isnan(no_s["interval_ms"])       # RQ-942: a missing number is NaN
