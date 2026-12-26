"""Sensitivity analysis: the median, the mean and the 20 % trimmed mean as the merge of the per-beat points.

The analysis is in benchmark.py; run it from the public folder of the repository with
``python -m benchmarks.ecg_fiducial_points.per_beat_merge {delineate,verify,score} --store DIR --run RUN_DIR``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_fiducial_points.per_beat_merge.benchmark import main

__all__ = ["main"]
