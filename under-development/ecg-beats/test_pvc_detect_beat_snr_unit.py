"""Smoke test of pvc_detect_beat_snr (under development) on a synthetic ECG with three wide ectopic beats.

Run from this folder, with the oset package installed or on PYTHONPATH: python -m pytest test_pvc_detect_beat_snr_unit.py

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pvc_detect_beat_snr import pvc_detect_beat_snr


def _gauss(t, a, b, c):
    return a * np.exp(-(t - c) ** 2 / (2 * b ** 2))


def test_synthetic_ectopic_beats():
    fs = 500.0
    t = np.arange(0, 80, 1 / fs)
    centers = np.arange(1, 79, 1.0)
    pvc = [20, 45, 60]
    x = 0.01 * np.random.default_rng(2).standard_normal(t.size)
    for k, c in enumerate(centers):
        if k in pvc:  # wide QRS and an inverted T wave
            x += _gauss(t, 1.5, 0.05, c) - _gauss(t, 0.7, 0.08, c + 0.25)
        else:
            x += _gauss(t, 1, 0.012, c) + _gauss(t, 0.25, 0.04, c + 0.3)
    peaks = np.round(centers * fs).astype(int)
    found, snr = pvc_detect_beat_snr(x, fs, peaks)
    assert set(peaks[pvc]) <= set(found)
    assert snr.size == peaks.size and np.max(snr[pvc]) < np.min(np.delete(snr, pvc))
