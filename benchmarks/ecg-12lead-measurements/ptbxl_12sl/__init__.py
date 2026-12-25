"""Measurement benchmark: PTB-XL (validation list of the split by patient v2), the measurements of
ecg_features_12lead against GE 12SL (PTB-XL+), ECGDeli compared.

The benchmark is in benchmark.py; run it from the repository root with
``python -m benchmarks.ecg_12lead_measurements.ptbxl_12sl``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_12lead_measurements.ptbxl_12sl.benchmark import main

__all__ = ["main"]
