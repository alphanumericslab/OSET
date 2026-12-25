"""Delineation benchmark: QTDB, the points against the first cardiologist (q1c), with the inter-observer floor.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.qtdb``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.qtdb.benchmark import main

__all__ = ["main"]
