"""Peak-detection benchmark: R peaks on the 12-lead LUDB records against the cardiologists' QRS marks.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_r_peak_detection.ludb``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_r_peak_detection.ludb.benchmark import main

__all__ = ["main"]
