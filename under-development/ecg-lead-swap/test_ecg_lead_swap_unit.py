"""Smoke tests of ecg_lead_lagged_cov and ecg_lead_swap_correct (under development) on synthetic leads: a simulated
electrode swap is found and corrected when the template comes from records with the same lead statistics.

Run from this folder, with the oset package installed or on PYTHONPATH: python -m pytest test_ecg_lead_swap_unit.py

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ecg_lead_lagged_cov import ecg_lead_lagged_cov
from ecg_lead_swap_correct import ecg_lead_swap_correct

from oset.ecg.modeling import ecg_electrode_to_lead_matrix


def test_lagged_cov():
    x = np.random.default_rng(0).standard_normal((3, 500))
    stats = ecg_lead_lagged_cov(x + 5, [0, 3])
    assert stats.shape == (2, 3, 3) and np.allclose(np.linalg.norm(stats, axis=(1, 2)), 1)
    c = np.cov(x, bias=True)
    assert np.allclose(stats[0], c / np.linalg.norm(c)) and np.allclose(stats, stats.transpose(0, 2, 1))
    with pytest.raises(ValueError):
        ecg_lead_lagged_cov(x, [500])


@pytest.mark.parametrize("num_leads,swap", [
    (6, [1, 0, 2]), (8, [2, 1, 0, 3, 4, 5, 6, 7, 8]), (12, [0, 1, 2, 3, 5, 4, 6, 7, 8]), (12, list(range(9)))])
def test_swap_is_corrected(num_leads, swap):
    A, _ = ecg_electrode_to_lead_matrix(num_leads)
    rng = np.random.default_rng(3)
    mix = rng.standard_normal((A.shape[1], 3))
    lags = [0, 5, 10]

    def record(electrode_order):
        s = np.cumsum(rng.standard_normal((3, 5000)), axis=1)
        s = s[:, 20:] - s[:, :-20]
        e = mix @ s + 0.1 * rng.standard_normal((A.shape[1], s.shape[1]))
        return A @ e, A @ e[electrode_order]

    template = np.mean([ecg_lead_lagged_cov(record(swap)[0], lags) for _ in range(10)], axis=0)
    true, swapped = record(swap)
    fixed, best, scores = ecg_lead_swap_correct(swapped, template, lags, num_best=2)
    assert np.allclose(fixed, true)
    assert list(np.argsort(swap)) == list(best[0]) and scores[0] > scores[1]
