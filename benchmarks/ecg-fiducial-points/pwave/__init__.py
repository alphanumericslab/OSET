"""Delineation benchmark: P-wave detection on BUT PDB and the PhysioNet P-wave annotations.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_fiducial_points.pwave``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.pwave.benchmark import main

__all__ = ["main"]
