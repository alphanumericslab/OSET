"""12-lead measurement benchmarks of OSET (not part of the oset package).

Entry point (run from the repository root): ``python -m benchmarks.ecg_12lead_measurements.ptbxl_12sl``, the measurements of
oset.ecg.features.ecg_features_12lead against GE 12SL's (PTB-XL+), with ECGDeli as a compared method. Shared:
entries.py (the measurement entries, their units and their columns in PTB-XL+), raw.py (the features of each
record, cached). See benchmarks/README.md and this folder's README.md; the protocol is in benchmarks/PROTOCOL.md and
benchmarks/config/.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
