"""Peak-detection benchmark: R peaks on the MIT-BIH arrhythmia database.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_r_peak_detection.mitdb``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_r_peak_detection.mitdb.benchmark import main

__all__ = ["main"]
