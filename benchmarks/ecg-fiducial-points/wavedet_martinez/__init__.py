"""Delineation benchmark: wavedet reproduced on QTDB with the protocol of Martinez et al. 2004.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.wavedet_martinez``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.wavedet_martinez.benchmark import main

__all__ = ["main"]
