"""Delineation benchmark: PTB-XL held-out records, the global intervals against GE 12SL (PTB-XL+).

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.ptbxl_12sl``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.ptbxl_12sl.benchmark import main

__all__ = ["main"]
