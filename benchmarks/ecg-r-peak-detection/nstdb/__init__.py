"""Peak-detection benchmark: R peaks on the MIT-BIH noise stress test records, per SNR.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_r_peak_detection.nstdb``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_r_peak_detection.nstdb.benchmark import main

__all__ = ["main"]
