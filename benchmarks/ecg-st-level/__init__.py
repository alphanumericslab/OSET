"""ST-level benchmarks of OSET (not part of the oset package).

Entry point (run from the repository root): ``python -m benchmarks.ecg_st_level.edb``, the ST deviation of OSET's
readings against the cardiologists' peak ST deviations of the European ST-T database. Shared: reference.py (the
EDB ST annotations), raw.py (the delineations and ST readings of the windows, cached). See benchmarks/README.md and
this folder's README.md; the protocol is in benchmarks/PROTOCOL.md and benchmarks/config/.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
