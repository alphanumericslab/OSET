"""ST-level benchmark: the European ST-T database, OSET's ST deviation against the cardiologists' peak ST deviations.

The benchmark is in benchmark.py; run it from the repository root with ``python -m benchmarks.ecg_st_level.edb``.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from benchmarks.ecg_st_level.edb.benchmark import main

__all__ = ["main"]
