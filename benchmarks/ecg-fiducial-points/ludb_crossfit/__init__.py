"""Delineation benchmark: LUDB, 5-fold record-level cross-fitting of the Bayesian fusion trained against the
cardiologists.

The benchmark is in benchmark.py, the fitting harness in crossfit.py; run it from the repository root with
``python -m benchmarks.ecg_fiducial_points.ludb_crossfit``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.ludb_crossfit.benchmark import main

__all__ = ["main"]
