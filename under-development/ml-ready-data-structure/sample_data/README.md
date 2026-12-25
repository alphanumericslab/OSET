# Sample data (not in the repository)

The example runs on ten 12-lead ECG records (500 Hz, WFDB format: `.hea` header and `.mat` signal
file with the variable `val`) of the CPSC 2018 database, as distributed by the PhysioNet/Computing in
Cardiology Challenge 2021 (version 1.0.3, `training/cpsc_2018/g1/`, records A0001 to A0010):
https://physionet.org/content/challenge-2021/1.0.3/

The records are not committed (the audit's `data_files` rule keeps MAT-files in `datasets/`). The
scripts read them from `datasets/test-data/ml-ready-data-structure/sample_data/` (relative path
`../../../datasets/test-data/ml-ready-data-structure/sample_data/` from `matlab/` and `python/`).
Download them from PhysioNet into that folder, with this layout (the subfolder shows that the
scripts search subfolders):

```
datasets/test-data/ml-ready-data-structure/sample_data/
├── A0003.hea, A0003.mat, ..., A0010.hea, A0010.mat
└── subfolder/
    └── A0001.hea, A0001.mat, A0002.hea, A0002.mat
```

The copies that were on the OSET `staging` branch (2024-08) are byte-identical to the PhysioNet
files: A0003 was compared with PhysioNet on 2026-12-22, and the MD5 checksums of all ten records
match those recorded in `../results/Example_ECG_ML_Ready_Python.json`.
