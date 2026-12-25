"""Delineation benchmark: time per record on held-out PTB-XL records.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.timing``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.timing.benchmark import main

__all__ = ["main"]
