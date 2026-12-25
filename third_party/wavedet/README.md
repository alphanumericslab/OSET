# wavedet: the wavelet-based ECG delineator of ecg-kit (GPL-2.0)

The wavedet ECG delineator (J. P. Martinez, R. Almeida, S. Olmos, A. P. Rocha, P. Laguna), as
packaged in ecg-kit 1.0 (M. Llamedo Soria, A. Demski; <https://github.com/marianux/ecg-kit>), ported
to Python (ecg-diagnosis project) and to MATLAB from the Python version, with the fixes made in OSET,
each behind a parameter that is true by default (`params.faithful = true` restores the original
behaviour). Port and fixes: R. Sameni, 2026.

## Purpose and relation to ecg-kit

This port was made for OSET's own comparisons: the 12-lead delineation fusion and the delineation
benchmarks. It follows the ecg-kit implementation and the authors' papers; the changes are limited to
the corrections those comparisons needed, each behind a parameter (`params.faithful = true` restores
ecg-kit's behaviour). It is not meant as an alternative to, or a replacement for, ecg-kit: for the
original code, its updates and its authors' support, see <https://github.com/marianux/ecg-kit> and
the papers cited below.

The reference design and implementation of wavedet are those of its authors and of ecg-kit. This
reimplementation for OSET, inspired by the ecg-kit code and the authors' published papers, is not a standard or reference implementation of wavedet: results obtained with
it, including the benchmark scores of OSET, are those of this reimplementation, not of wavedet. For
wavedet's own results, see the authors' papers and ecg-kit.

**Licence: GPL-2.0**, the licence of ecg-kit ([LICENSE](LICENSE); copies in `matlab/` and `python/`).
This folder is kept under that licence, apart from OSET (AGPL-3.0-or-later). OSET developers ported and
maintain it, but it is kept under its original licence.

| Folder | Content |
|---|---|
| `matlab/+oset_wavedet/` | MATLAB package: `oset_wavedet.ecg_delineate_wavedet` and its private helpers (`private/wavedet_*.m`, the cached filter banks `*.json`) |
| `python/` | Python package `oset-wavedet` (import `oset_wavedet`): `ecg_delineate_wavedet`, `DEFAULTS`, `FIX_FLAGS`, `OUT_KEYS` and the private modules `_filters`, `_lead`, `_mat`, `_pwave`, `_qrs`, `_slr`, `_twave` |

## Use from OSET

OSET calls it through `ecg_delineate_wavedet` (MATLAB `matlab/tools/ecg/delineation/`, Python
`oset.ecg.delineation`), which holds no wavedet code, and through the 12-lead delineation
(`ecg_delineate_12lead`: `fiducial_source` `'wavedet'`, and the default `'bayes'` fusion) and features
(`ecg_features_12lead`).

- MATLAB: `setup_oset` adds `third_party/wavedet/matlab` to the path in a clone of the repository.
  Without it, `ecg_delineate_wavedet` raises `OSET:missingDependency` (`require_wavedet`).
- Python: an optional package of OSET, installed with `pip install ./third_party/wavedet/python` from
  the repository root (the folder that contains `python/` and `third_party/`). Without it, `ecg_delineate_wavedet` raises a
  `ModuleNotFoundError` with the install command (`oset._optional.require_wavedet`), and the tests that
  need it are skipped.

The tests (`matlab/tests/unit/test_ecg_delineate_wavedet.m`, `python/tests/unit/test_ecg_delineate_wavedet.py`),
the parity cases (`tests/reference/cases/ecg_delineate_wavedet.json`) and the benchmarks
(`benchmarks/ecg-fiducial-points/wavedet_martinez/`) are part of OSET and run it through `ecg_delineate_wavedet`.

## References

- Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation on
  standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
- Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using spatially projected leads
  from wavelet transform loops. IEEE Trans Biomed Eng 2009;56(8):1996-2005. doi:10.1109/TBME.2009.2021658
- Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular signal processing. J Open Res
  Softw 2016;4:e8. doi:10.5334/jors.86
