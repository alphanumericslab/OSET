"""Wavedet variants benchmark: OSET's wavedet reimplementation against the original ecg-kit 1.0 code, from a run
folder of the archive.

The benchmark is in benchmark.py; run it from the repository root with
``python -m benchmarks.ecg_wavedet_variants.implementations --run RUN_DIR``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_wavedet_variants.implementations.benchmark import main

__all__ = ["main"]
