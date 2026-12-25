"""Delineation benchmark: the sensitivity of the delineation to its options, one documented option changed at a time.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.options``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.options.benchmark import main

__all__ = ["main"]
