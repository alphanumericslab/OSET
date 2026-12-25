"""Delineation benchmark: the global intervals of ecg_features_12lead from the fused points (the default) against
the fused features (each interval fused across delineators), cardiologists first, then GE 12SL.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.features_fusion``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.features_fusion.benchmark import main

__all__ = ["main"]
