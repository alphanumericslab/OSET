"""Delineation benchmark: LUDB, each lead's points against the cardiologists' marks in the same lead.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.ludb_lead``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.ludb_lead.benchmark import main

__all__ = ["main"]
