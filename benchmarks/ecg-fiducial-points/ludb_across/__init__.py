"""Delineation benchmark: LUDB, the global points against the cardiologists' across-lead extremes.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.ludb_across``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.ludb_across.benchmark import main

__all__ = ["main"]
