"""Smoke test of esdas (under development) on two simulated coupled sources mixed onto four noisy channels.

Run from this folder, with the oset package installed or on PYTHONPATH: python -m pytest test_esdas_unit.py

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from esdas import esdas


def test_coupled_sources():
    rng = np.random.default_rng(1)
    A = np.array([[0.95, 0.25], [0.0, 0.6]])  # source 2 drives source 1
    H = rng.standard_normal((4, 2))
    n = 40000
    s = np.zeros((2, n))
    for k in range(1, n):
        s[:, k] = A @ s[:, k - 1] + rng.standard_normal(2)
    x = H @ s + 0.5 * rng.standard_normal((4, n))
    y, Hh, W, info = esdas(x, A, seed=0)
    assert y.shape == (2, n) and Hh.shape == (4, 2) and W.shape == (2, 4)
    assert np.allclose(W @ Hh, np.eye(2), atol=1e-8)
    # worst interference to signal ratio of the global matrix W H, over the outputs
    G2 = np.sort((W @ H) ** 2, axis=1)
    assert 10 * np.log10(np.max(G2[:, :-1].sum(axis=1) / G2[:, -1])) < -20
    # the noise variance of the channels is 0.25
    assert np.allclose(np.diag(info["R"]), 0.25, atol=0.1)
    assert np.isclose(info["q"].sum(), 2)


def test_input_checks():
    x = np.random.default_rng(0).standard_normal((2, 100))
    with pytest.raises(ValueError, match="stable"):
        esdas(x, np.array([[1.1, 0.0], [0.0, 0.5]]))
    with pytest.raises(ValueError, match="channels"):
        esdas(x[:1], np.diag([0.9, 0.5]))
