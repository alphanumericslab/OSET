# OSET's WFDB readers (archived)

`wfdb_desc` (WFDB header parser) and `read_samp` (WFDB signal reader, formats 8, 16, 24, 32, 80 and 212, with
the byte offset of `16+24`), in MATLAB (`.m`) and Python (`.py`), as they were in `matlab/tools/io/` and
`python/src/oset/io/` when they were archived (2026-12-21). The maintainer's decision (2026-12-21): WFDB reading is delegated to WFDB-x (https://wfdb-x.org,
https://github.com/alphanumericslab/wfdb-x; R. Sameni, "Conformance-Tested Implementations of the WFDB Software
Package in Seven Programming Languages", arXiv 2611.01358), which implements the WFDB library in MATLAB/Octave,
Python and five other languages. Both known defects of these readers are fixed by the switch: the gain field was
parsed by taking the first two numbers anywhere in it (`100/m2` gave baseline 2, `1e3` was split; item 127), and
the signal-line fields were read by position, so a header without the number of samples failed (item 129).

| Archived | Replacement (MATLAB) | Replacement (Python) |
|---|---|---|
| `wfdb_desc(record)` | `wfdbx.read_header(record)` | `from wfdbx import read_header` |
| `[data, fs] = read_samp(record)` | `rec = wfdbx.read_record(record, 'physical', true)`; `data = rec.signals'` | `from wfdbx import read_record`; `read_record(record, physical=True).signals.T` |

On every valid record checked (the test records of `tests/reference/inputs/wfdb`, the sample record ecg_0006, 430
records of LUDB, QTDB, BUT PDB, PWAVE, MIT-BIH and NSTDB (all their records), and 987 PTB-XL records), WFDB-x gives the same samples, sampling
frequency, gains, units and signal names (`read_record` with `physical` true). Differences: a signal without a gain is
uncalibrated (gain 0) and `physical` reading refuses it (the archived reader assumed 200); a signal without a
description gets WFDB's default name ("record R, signal N"; it was empty).

The deprecated MATLAB wrappers `matlab/tools/deprecated/wfdb_desc.m` and `read_samp.m` keep the old calls working
(they warn and read with WFDB-x). The Python functions were never released (oset 4.0.0.dev0) and have no wrapper.
WFDB-x is an optional package, installed separately (2026-12-22): in MATLAB, add its `matlab` folder to the path
(see `matlab/README.md`; without it the wrappers stop with `OSET:missingDependency`); in Python,
`pip install wfdb-x`.
This folder is not on the MATLAB path and is not shipped.
