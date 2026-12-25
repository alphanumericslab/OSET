"""Delineation benchmark: PTB-XL validation records, the global intervals and points against Uni-G (University of
Glasgow; PTB-XL+).

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.ptbxl_unig``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.ptbxl_unig.benchmark import main

__all__ = ["main"]
