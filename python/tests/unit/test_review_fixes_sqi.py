"""Regression tests of the trivial fixes of the review round in oset.sqi (2026): the flat-time window of
sqi_ecg_12lead, the peak alignment of sqi_matched_filter_rr_regularity, and column vectors as one channel in
sqi_stroke_count, sqi_beat_snr and sqi_flat_segments. Mirrored by matlab/tests/unit/test_review_fixes_sqi.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg._detections_12lead import mains_notched
from oset.sqi import (
    sqi_beat_snr,
    sqi_ecg_12lead,
    sqi_flat_segments,
    sqi_matched_filter_rr_regularity,
    sqi_stroke_count,
)

pytestmark = pytest.mark.unit


def _failed_delineation(x):
    """A one-lead delineation without R peaks (the layout of ecg_delineate_12lead's failure result)."""
    return {"leads": ["II"], "ecg_filtered": x.copy(), "r_peaks": np.zeros(0, dtype=int), "named_points": {},
            "info": {}, "dominant": np.zeros(0, dtype=bool), "avg_beat": np.zeros((1, 0)),
            "beat_labels": np.zeros(0, dtype=int), "beat_lags": np.zeros(0, dtype=int), "cluster_corr": np.zeros(0)}


def test_ecg_12lead_flat_time_uses_flat_segments_window():
    # 300 ms at 1015 Hz is 304.5 samples: sqi_flat_segments uses 304 (half to even); the flat time used 305
    fs = 1015.0
    t = np.arange(3040) / fs
    x = 1000.0 * np.sin(2 * np.pi * 7.0 * t)
    x[:1300] = 0.0
    x = x[None, :]
    flat, _ = sqi_flat_segments(mains_notched(x, fs), fs, 300.0)
    k = int(flat.sum())
    assert k == 3
    # threshold between k*304/fs (flat time now) and k*305/fs (flat time before the fix)
    q = sqi_ecg_12lead(x, fs, _failed_delineation(x), ["II"], partial_min_s=k * 304.5 / fs)
    assert q["present"] == [True] and q["partial"] == [False]
    q = sqi_ecg_12lead(x, fs, _failed_delineation(x), ["II"], partial_min_s=k * 304.0 / fs)
    assert q["partial"] == [True]


def test_matched_filter_rr_regularity_peaks_on_qrs_centres():
    fs = 500.0
    n = np.arange(4000)
    x = 0.01 * np.cos(2 * np.pi * n / 37.0)
    centres = np.arange(200, 4000, 400)
    for c in centres:
        x = x + np.exp(-((n - c) / fs) ** 2 / 0.007 ** 2)
    _, peaks, ch = sqi_matched_filter_rr_regularity(x, 1.25, fs)
    assert ch == 0
    np.testing.assert_array_equal(np.flatnonzero(peaks), centres)


@pytest.mark.parametrize("name", ["stroke_count", "beat_snr", "flat_segments"])
def test_column_vector_is_one_channel(name):
    fs = 250.0
    x = 500.0 * np.sin(2 * np.pi * 30.0 * np.arange(1000) / fs)
    calls = {"stroke_count": lambda v: sqi_stroke_count(v, fs),
             "beat_snr": lambda v: sqi_beat_snr(v, np.arange(100, 900, 200), fs),
             "flat_segments": lambda v: sqi_flat_segments(v, fs)}
    ref = calls[name](x[None, :])
    for v in (x, x[:, None]):
        out = calls[name](v)
        for a, b in zip(out, ref):
            np.testing.assert_array_equal(np.asarray(a), np.asarray(b))
