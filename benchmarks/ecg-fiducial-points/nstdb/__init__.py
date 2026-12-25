"""Delineation benchmark: noise robustness on the MIT-BIH noise stress test records.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.nstdb``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.nstdb.benchmark import main

__all__ = ["main"]
